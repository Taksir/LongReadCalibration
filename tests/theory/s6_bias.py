"""S6.1 to S6.7: value of a long read under a short-read bias, and calibration with other lines (statements S6.x)."""
import itertools
import math

import numpy as np


def risk(n, b, v, k):
    return (k * k * b + n * v) / (k + n) ** 2


def value(n, b, v, k):
    return n * (b * (2 * k + n) - v) / (k + n) ** 2


def exact_risk(theta, q, n, k):
    """E |(k q + N)/(k + n) - theta|^2 by enumeration of all multinomial counts."""
    T, tot = len(theta), 0.0
    for c in itertools.product(range(n + 1), repeat=T - 1):
        if sum(c) > n:
            continue
        N = np.array(c + (n - sum(c),), float)
        logp = math.lgamma(n + 1) - sum(math.lgamma(x + 1) for x in N) + float((N * np.log(theta)).sum())
        tot += math.exp(logp) * float((((k * q + N) / (k + n) - theta) ** 2).sum())
    return tot


def run_s61(n_inst=60, seed=1):
    """Largest relative gap between the closed form and exact enumeration, short-read estimate fixed."""
    rng, worst = np.random.default_rng(seed), 0.0
    for _ in range(n_inst):
        T = int(rng.integers(2, 4))
        theta, q = rng.dirichlet(np.ones(T)), rng.dirichlet(np.ones(T))
        n, k = int(rng.integers(1, 13)), float(rng.uniform(0.5, 30))
        b, v = float(((q - theta) ** 2).sum()), 1 - float((theta ** 2).sum())
        e = exact_risk(theta, q, n, k)
        worst = max(worst, abs(e - risk(n, b, v, k)) / e, abs((b - e) - value(n, b, v, k)))
    return worst


def run_s61_random_q(seed=2, draws=400_000):
    """Monte Carlo with a biased and noisy short-read estimate: largest |z| of the closed form over four cases."""
    rng, z = np.random.default_rng(seed), []
    for m, n, k in ((20, 5, 10.0), (200, 5, 10.0), (50, 30, 3.0), (1000, 2, 30.0)):
        theta, centre = rng.dirichlet(np.ones(4)), rng.dirichlet(np.ones(4))
        q = rng.multinomial(m, centre, size=draws) / m
        N = rng.multinomial(n, theta, size=draws)
        x = (((k * q + N) / (k + n) - theta) ** 2).sum(1)
        b = float(((centre - theta) ** 2).sum()) + (1 - float((centre ** 2).sum())) / m
        z.append(abs(x.mean() - risk(n, b, 1 - float((theta ** 2).sum()), k)) / (x.std() / math.sqrt(draws)))
    return max(z)


def run_s62(n_inst=500, seed=3):
    """Best weight on a fine grid against v/b (largest relative gap) and the minimum against bv/(v+nb)."""
    rng, gap, gmin = np.random.default_rng(seed), 0.0, 0.0
    r = np.geomspace(0.5, 2, 2001)
    for _ in range(n_inst):
        b, v, n = rng.uniform(0.001, 1), rng.uniform(0.01, 0.95), int(rng.integers(1, 300))
        e = risk(n, b, v, r * v / b)
        gap = max(gap, abs(r[np.argmin(e)] - 1))
        gmin = max(gmin, abs(e.min() * (v + n * b) / (b * v) - 1))
    return gap, gmin


def run_s63(n_inst=2000, seed=4):
    """Violations of the three thresholds of S6.3 on both sides (a, b, c) and of the limit (d)."""
    rng, bad = np.random.default_rng(seed), [0, 0, 0, 0]
    n = np.concatenate([np.linspace(0, 5, 501)[1:], np.geomspace(5, 5000, 1000)])
    for _ in range(n_inst):
        v, k = rng.uniform(0.01, 0.95), rng.uniform(0.5, 40)
        b = v / k * rng.uniform(0.05, 1.5)
        h, e = value(n, b, v, k), risk(n, b, v, k)
        bad[0] += bool(((h > 0) != (n > v / b - 2 * k))[np.abs(h) > 1e-12].any())
        falls = (np.diff(np.concatenate([[b], e])) <= 1e-15).all()
        bad[1] += falls != (b >= v / (2 * k)) and abs(b * 2 * k / v - 1) > 0.02
        star = (np.diff(h / n) <= 1e-15).all()
        bad[2] += star != (b >= 2 * v / (3 * k)) and abs(1.5 * b * k / v - 1) > 0.02
        bad[3] += abs(value(1e9, b, v, k) - b) > 1e-6
    return bad


def run_s64(n_inst=200, G=8, seed=5, delta=0.1):
    """Panels with the bias value, by brute force: max G against max KP for small and large b, and the grid bound."""
    rng = np.random.default_rng(seed)
    masks = np.array(list(itertools.product([0, 1], repeat=G)), bool)
    out = dict(gap_large_b=0.0, gap_small_b=0.0, small_b_genes_not_monotone=0, worst_grid_ratio=1.0)
    for kind in ("large_b", "small_b"):
        for _ in range(n_inst):
            w, v, k, B = rng.lognormal(0, 1.2, G), rng.uniform(0.05, 0.9, G), rng.uniform(1, 20), rng.uniform(5, 200)
            b = v / k * (rng.uniform(2 / 3, 6, G) if kind == "large_b" else rng.uniform(0.01, 0.6, G))
            out["small_b_genes_not_monotone"] += int((b < v / (2 * k)).sum())
            W = masks @ w
            real = np.array([value(B * w[s] / max(x, 1e-300), b[s], v[s], k).sum() for x, s in zip(W, masks)])

            def kp(C):
                x = np.where(W <= C * (1 + 1e-12), masks @ value(B * w / C, b, v, k), -np.inf)
                return int(np.argmax(x)), float(x.max())

            top = max(kp(C)[1] for C in W[1:])
            out[f"gap_{kind}"] = max(out[f"gap_{kind}"], abs(top - real.max()) / max(real.max(), 1e-3))
            if kind == "large_b":
                grid = w.min() * (1 + delta) ** np.arange(math.ceil(math.log(w.sum() / w.min(), 1 + delta)) + 1)
                got = max(real[kp(C)[0]] for C in grid)
                out["worst_grid_ratio"] = min(out["worst_grid_ratio"], got / real.max())
    out["grid_bound"] = 1 / (1 + delta)
    return out


def run_s65(seed=6, n_inst=200):
    rng, ok = np.random.default_rng(seed), True
    for _ in range(n_inst):
        s, v, beta, n = rng.uniform(0.1, 2), rng.uniform(0.05, 0.9), rng.uniform(0.001, 0.5), int(rng.integers(1, 100))
        m = np.geomspace(1, 1e9, 200)
        best = lambda b: n * b * b / (v + n * b)  # noqa: E731
        ok &= best(s / m[-1]) < 1e-9 and (best(beta + s / m) > best(beta)).all()
        ok &= (v / (beta + s / m) < v / beta).all()
    return bool(ok)


def calibration_risk(w, n, C, E, L):
    return (1 + 1 / n) * ((1 - w) ** 2 * C + w * w * E) + L / n


def run_s66(seed=7, draws=200_000):
    """Monte Carlo of the calibrated usage with a large offset: largest |z| of the closed form over cases and weights."""
    rng, z = np.random.default_rng(seed), []
    for n, C, E, L in ((1, 0.02, 0.03, 0.01), (3, 0.05, 0.01, 0.0), (7, 0.01, 0.04, 0.02)):
        T = 3
        part = lambda total, k: rng.normal(size=(draws, k, T)) * math.sqrt(total / T)  # noqa: E731
        offset, mu = np.array([0.5, -0.4, -0.1]), np.array([0.2, 0.5, 0.3])
        theta = mu + part(C, n + 1)
        q, long = theta + offset + part(E, n + 1), theta + part(L, n + 1)
        for w in (0.0, 0.3, 0.5, C / (C + E), 1.0):
            u = long[:, 1:].mean(1) + w * (q[:, 0] - q[:, 1:].mean(1))
            x = ((u - theta[:, 0]) ** 2).sum(1)
            z.append(abs(x.mean() - calibration_risk(w, n, C, E, L)) / (x.std() / math.sqrt(draws)))
    return max(z)


def run_s67(seed=8, n_inst=2000):
    """Best weight on a grid, the two conditions for weight 1/2, and the bound 4/3: number of violations of each."""
    rng, bad, grid = np.random.default_rng(seed), [0, 0, 0, 0], np.linspace(0, 1, 2001)
    for _ in range(n_inst):
        C, E, n = *10 ** rng.uniform(-3, 0, 2), int(rng.integers(1, 20))
        e = calibration_risk(grid, n, C, E, 0.0)
        zero, half, one = calibration_risk(np.array([0, 0.5, 1]), n, C, E, 0.0)
        bad[0] += abs(grid[e.argmin()] - C / (C + E)) > 1e-3
        bad[1] += (half <= zero) != (E <= 3 * C)
        bad[2] += (half <= one) != (C <= 3 * E)
        bad[3] += 1 / 3 <= C / E <= 3 and half > 4 / 3 * (1 + 1 / n) * C * E / (C + E) * (1 + 1e-9)
    return bad


if __name__ == "__main__":
    print("S6.1 worst gap to exact enumeration", run_s61())
    print("S6.1 Monte Carlo, largest |z|", run_s61_random_q())
    print("S6.2 worst gaps (weight, minimum)", run_s62())
    print("S6.3 violations (a, b, c, d)", run_s63())
    print("S6.4", run_s64())
    print("S6.5 holds", run_s65())
    print("S6.6 Monte Carlo, largest |z|", run_s66())
    print("S6.7 violations (best weight, against 0, against 1, bound 4/3)", run_s67())
