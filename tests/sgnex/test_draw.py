"""Subsampling of test reads: counts add up and never exceed the pool."""
import numpy as np

from sgnex.experiment import draw_reads


def _zs():
    rng = np.random.default_rng(1)
    return [rng.integers(0, 50, size=int(rng.integers(2, 6))).astype(float) for _ in range(40)]


def test_draw_budget_and_pool():
    zs = _zs()
    S = np.array([1, 5, 7, 20, 33])
    pool = int(sum(zs[i].sum() for i in S))
    rng = np.random.default_rng(3)
    got, taken, tot = draw_reads(zs, S, 100, rng)
    assert tot == pool
    assert taken == 100 == int(sum(z.sum() for _, z in got))
    for i, z in got:
        assert (z <= zs[i]).all() and i in S
    got, taken, tot = draw_reads(zs, S, 10 * pool, rng)  # capped at the pool
    assert taken == pool


def test_draw_background_is_extra_and_disjoint():
    zs = _zs()
    S = np.array([2, 4])
    rng = np.random.default_rng(5)
    got, taken, tot = draw_reads(zs, S, 50, rng, n_bg=80)
    total = int(sum(z.sum() for _, z in got))
    assert total == 130 or total == 80 + taken
    for i, z in got:
        assert (z <= zs[i] + 1e-9).all()
