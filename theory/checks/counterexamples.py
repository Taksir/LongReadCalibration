"""Printable counterexamples for the refuted claims S2.7, S4.4(b), S4.4(c) and S4.7(b).

Each instance is searched with a fixed seed, then rounded to 3 decimals, and the violation is recomputed from the
rounded numbers. Only instances whose violation survives rounding with a clear margin are kept, so the numbers
printed in the manuscript reproduce the refutation exactly as written.
Run:  python3 theory/checks/counterexamples.py   (writes results/theory_checks/counterexamples.tsv, a few seconds)
"""
import itertools
import os

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
OUT = os.path.join(ROOT, "results", "theory_checks")
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(20261210 + 12)
rows = []


def risk(J):
    return float(np.trace(np.linalg.inv(J)))


def panel_gain(S, w, v, a, b, B):
    if not S:
        return 0.0
    W = sum(w[g] for g in S)
    return sum(v[g] / a[g] - v[g] / (a[g] + b[g] * B * w[g] / W) for g in S)


def brute(w, v, a, b, B):
    best, bestS = 0.0, ()
    for k in range(1, len(w) + 1):
        for S in itertools.combinations(range(len(w)), k):
            val = panel_gain(S, w, v, a, b, B)
            if val > best:
                best, bestS = val, S
    return best, bestS


def fmt(x):
    return "[" + ", ".join(f"{y:g}" for y in np.ravel(x)) + "]"


# S2.7: gain of H = h h' rises after adding K = k k' (W = I, d = 2)
for _ in range(100000):
    X = np.round(rng.uniform(-2, 2, size=(2, 2)), 3)
    J = np.round(X @ X.T + 0.01 * np.eye(2), 3)
    k, h = np.round(rng.normal(size=2), 3), np.round(rng.normal(size=2), 3)
    if np.linalg.eigvalsh(J).min() <= 1e-3:
        continue
    K, H = np.outer(k, k), np.outer(h, h)
    g1 = risk(J) - risk(J + H)
    g2 = risk(J + K) - risk(J + K + H)
    if g2 > 1.2 * g1 and g1 > 0.05:
        rows.append(("S2.7", "J (row-major, symmetric 2x2)", fmt(J)))
        rows.append(("S2.7", "k (K = k k')", fmt(k)))
        rows.append(("S2.7", "h (H = h h')", fmt(h)))
        rows.append(("S2.7", "gain of H at J, and at J + K", f"{g1:.6f}, {g2:.6f}"))
        break

# S4.4(b), (c): scalar family R_g(n) = v_g/(a_g + b_g n), capture shares w_g/W(S), budget B
sub = sup = None
for _ in range(200000):
    w = np.round(rng.uniform(0.1, 10, 3), 3); v = np.round(rng.uniform(0.1, 2, 3), 3)
    a = np.round(rng.uniform(0.1, 3, 3), 3); b = np.round(rng.uniform(0.01, 2, 3), 3); B = round(float(rng.uniform(1, 50)), 3)
    m_small = panel_gain((0, 2), w, v, a, b, B) - panel_gain((0,), w, v, a, b, B)
    m_large = panel_gain((0, 1, 2), w, v, a, b, B) - panel_gain((0, 1), w, v, a, b, B)
    if sub is None and m_large > m_small + 0.05:
        sub = (w, v, a, b, B, m_small, m_large)
    if sup is None and m_large < m_small - 0.05:
        sup = (w, v, a, b, B, m_small, m_large)
    if sub is not None and sup is not None:
        break
for tag, inst, what in [("S4.4(b)", sub, "not submodular: G(A+2)-G(A) < G(B+2)-G(B) with A={0}, B={0,1}"),
                        ("S4.4(c)", sup, "not supermodular: G(A+2)-G(A) > G(B+2)-G(B) with A={0}, B={0,1}")]:
    w, v, a, b, B, ms, ml = inst
    rows.append((tag, "w, v, a, b (genes 0, 1, 2)", f"w={fmt(w)} v={fmt(v)} a={fmt(a)} b={fmt(b)}"))
    rows.append((tag, "budget B", f"{B:g}"))
    rows.append((tag, what, f"{ms:.6f} vs {ml:.6f}"))

# S4.7(b): exact optimum is not a threshold set of h_g(mu*)/w_g at its own price
for _ in range(100000):
    w = np.round(rng.uniform(0.5, 20, 5), 3); v = np.round(rng.uniform(0.5, 2, 5), 3)
    a = np.round(rng.uniform(0.2, 3, 5), 3); b = np.round(rng.uniform(0.05, 1, 5), 3); B = round(float(rng.uniform(5, 100)), 3)
    opt, S = brute(w, v, a, b, B)
    C = sum(w[g] for g in S)
    h = np.array([v[g] / a[g] - v[g] / (a[g] + b[g] * (B / C) * w[g]) for g in range(5)])
    r = h / w
    ins = [r[g] for g in S]; outs = [(r[g], g) for g in range(5) if g not in S]
    if outs and max(outs)[0] > min(ins) * 1.05:
        g_out = max(outs)[1]
        g_in = min(S, key=lambda g: r[g])
        rows.append(("S4.7(b)", "w, v, a, b (genes 0..4)", f"w={fmt(w)} v={fmt(v)} a={fmt(a)} b={fmt(b)}"))
        rows.append(("S4.7(b)", "budget B", f"{B:g}"))
        rows.append(("S4.7(b)", "optimal panel and its gain (brute force)", f"{set(S)}, {opt:.6f}"))
        rows.append(("S4.7(b)", "index h_g(mu*)/w_g for genes 0..4", fmt(np.round(r, 5))))
        rows.append(("S4.7(b)", "excluded gene with higher index than an included gene",
                     f"gene {g_out} ({r[g_out]:.5f}) out, gene {g_in} ({r[g_in]:.5f}) in"))
        break

with open(os.path.join(OUT, "counterexamples.tsv"), "w") as fh:
    fh.write("claim\tquantity\tvalue\n")
    for r_ in rows:
        fh.write("\t".join(r_) + "\n")
for r_ in rows:
    print("\t".join(r_))
assert len({r_[0] for r_ in rows}) == 4, "a counterexample was not found"
