"""Panel design when the short-read estimate carries a bias that more short reads do not remove.

Per-gene model. The short reads act as a prior guess with fixed weight kappa (in long-read equivalents), and the
squared bias of that guess is b. After n long reads the shrinkage estimate has expected squared error

    e(n) = b (kappa / (kappa + n))^2 + v n / (kappa + n)^2,      v = 1 - sum_t theta_t^2 (multinomial variance),

so the value of n reads is e(0) - e(n) = b (1 - (kappa / (kappa + n))^2) - v n / (kappa + n)^2. The bias b is learned
from samples in which both read types are available; it does not come from the sample that the panel is designed for.
"""
import numpy as np


def temper(y, kappa):
    """Short-read class counts scaled down so that they weigh at most kappa reads."""
    n = float(np.sum(y))
    return np.asarray(y, float) * (min(1.0, kappa / n) if n > 0 else 1.0)


def bias_value(n, b, v, kappa):
    """Expected drop in squared error after n long reads (arrays broadcast over genes)."""
    n = np.asarray(n, float)
    return b * (1.0 - (kappa / (kappa + n)) ** 2) - v * n / (kappa + n) ** 2


def panel_depth(S, B, w, G):
    """Expected reads per gene when B reads are shared among the genes of S in proportion to w."""
    lam = np.zeros(G)
    lam[S] = B * w[S] / w[S].sum()
    return lam


def capacity_panel(value, w, B, k, grid=100):
    """Greedy panel of at most k genes on a grid of capacities.

    value: function that maps expected reads per gene (length G) to value per gene. For each total abundance C the
    depth of a chosen gene is B w / C; genes enter in order of value per unit of abundance, and in order of value,
    while they fit into C. The best panel over the grid, scored at its real depth, is returned (sorted indices).
    """
    G = len(w)
    best, best_S = -np.inf, None
    for C in np.geomspace(np.sort(w)[:20].sum(), w.sum(), grid):
        v = value(B / C * w)
        for order in (np.argsort(-v / w, kind="stable"), np.argsort(-v, kind="stable")):
            S, used = [], 0.0
            for g in (order[: 6 * k] if k < G else order):
                if v[g] > 0 and used + w[g] <= C:
                    S.append(g)
                    used += w[g]
                    if len(S) == k:
                        break
            if not S:
                continue
            S = np.array(S)
            score = value(panel_depth(S, B, w, G))[S].sum()
            if score > best:
                best, best_S = score, S
    return np.sort(best_S)
