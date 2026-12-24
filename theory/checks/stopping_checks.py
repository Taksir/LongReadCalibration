"""Numerical checks of the stopping-rule statements (S5.x) and of the S2.8 counterexample.

These are the theory's own checks, not an independent test.
Run:  python3 theory/checks/stopping_checks.py
Writes results/theory_checks/stopping_checks.tsv and results/theory_checks/stopping_examples.tsv.
Seeded and deterministic. Run time: a few minutes on 4 cores.
"""
import itertools
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from genemodel import (fisher_linear, fisher_short_theta, long_read_matrix, phi_from_theta,
                       short_read_matrices, tangent_basis)

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
OUT = os.path.join(ROOT, "results", "theory_checks")
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(20261210 + 5)
rows, examples = [], []


def record(sid, name, ok, detail):
    rows.append((sid, name, "PASS" if ok else "FAIL", detail))
    print(f"{sid:6s} {'PASS' if ok else 'FAIL'}  {name}: {detail}", flush=True)


def ex(key, name, value):
    examples.append((key, name, value))


def rpsd(d, r=None):
    X = rng.normal(size=(d, r or d))
    return X @ X.T


def rand_colstoch(S, T, density=0.6):
    while True:
        M = rng.random((S, T)) * (rng.random((S, T)) < density)
        if (M.sum(0) > 0).all() and (M.sum(1) > 0).all():
            return M / M.sum(0)


# ---------------- Fisher-form helpers ----------------
def R(J0, IL, W, n):
    return float(np.trace(W @ np.linalg.inv(J0 + n * IL)))


def D(J0, IL, W, n):
    Ji = np.linalg.inv(J0 + n * IL)
    return float(np.trace(W @ Ji @ IL @ Ji))


def D2(J0, IL, W, n):  # R''
    Ji = np.linalg.inv(J0 + n * IL)
    return float(2 * np.trace(W @ Ji @ IL @ Ji @ IL @ Ji))


def root_D(Dfun, lc, hi=1.0):
    """Smallest n >= 0 with Dfun(n) <= lc (Dfun continuous, Dfun -> 0)."""
    if Dfun(0.0) <= lc:
        return 0.0
    while Dfun(hi) > lc:
        hi *= 2
    lo = 0.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if Dfun(mid) > lc:
            lo = mid
        else:
            hi = mid
        if hi - lo < 1e-12 * max(1.0, hi):
            break
    return hi


# ---------------- toy genes (same as run_checks.py) ----------------
L = 150
GENES = {
    "combo": [[(0, 200), (300, 400), (700, 1700), (1800, 1900), (2200, 2400)],
              [(0, 200), (300, 400), (700, 1700), (2000, 2100), (2200, 2400)],
              [(0, 200), (500, 600), (700, 1700), (1800, 1900), (2200, 2400)],
              [(0, 200), (500, 600), (700, 1700), (2000, 2100), (2200, 2400)]],
    "alt5": [[(0, 120), (300, 2300)], [(150, 270), (300, 2300)]],
    "alt3": [[(0, 2000), (2100, 2500)], [(0, 2000), (2600, 3000)]],
    "cassette": [[(0, 800), (900, 1000), (1100, 2000)], [(0, 800), (1100, 2000)]],
    "three": [[(0, 500), (600, 700), (800, 1300)], [(0, 500), (800, 1300)], [(0, 500), (600, 700), (750, 1300)]],
}


def gene_setup(name, full_frac=0.3):
    g = GENES[name]
    _, Cm, _, _, eff = short_read_matrices(g, L)
    B, _ = long_read_matrix(g, full_frac, 100)
    return Cm, B, eff, tangent_basis(len(g))


# =====================================================================
# S5.1 lemma: 1/R is concave (R R'' >= 2 R'^2) and the hyperbolic lower envelope
# =====================================================================
worst, worst_env, worst_scalar = np.inf, np.inf, 0.0
for _ in range(4000):
    d = int(rng.integers(1, 7))
    J0 = rpsd(d) + 1e-3 * np.eye(d)
    IL = rpsd(d, int(rng.integers(1, d + 1)))
    W = rpsd(d, int(rng.integers(1, d + 1)))
    n = float(rng.exponential(5))
    r, dd, r2 = R(J0, IL, W, n), D(J0, IL, W, n), D2(J0, IL, W, n)
    if dd > 1e-12 * r:
        worst = min(worst, r * r2 / (2 * dd * dd))
    r0, d0 = R(J0, IL, W, 0), D(J0, IL, W, 0)
    worst_env = min(worst_env, r / (r0 * r0 / (r0 + n * d0)))
for _ in range(200):  # scalar family: equality
    a, b, v, n = rng.exponential(size=4)
    J0, IL, W = np.array([[a]]), np.array([[b]]), np.array([[v]])
    worst_scalar = max(worst_scalar, abs(R(J0, IL, W, n) * D2(J0, IL, W, n) / (2 * D(J0, IL, W, n) ** 2) - 1))
record("S5.1", "R R'' >= 2 R'^2 (1/R concave), 4000 random (J0, I_L, W)", worst >= 1 - 1e-9,
       f"min R R''/(2 R'^2) = {worst:.12f}")
record("S5.1", "hyperbolic envelope R(n) >= R(0)^2/(R(0) + n Delta(0))", worst_env >= 1 - 1e-9,
       f"min ratio = {worst_env:.12f}")
strict_ok = True
for _ in range(200):
    a, b, v = rng.exponential(size=3)
    n1, gap = rng.exponential(5), rng.exponential(5)
    Dl = lambda x: v * b / (a + b * x) ** 2
    lhs = 1 / Dl(n1 + gap) - 1 / Dl(n1)
    rhs = 2 * gap / (v / (a + b * n1))
    strict_ok &= lhs > rhs
lhs1 = (1 + 1) ** 2 - 1.0
record("S5.1", "(b) is strict in the scalar family for n2 > n1 (v = a = b = 1, n1 = 0, n2 = 1: 3 vs 2)",
       strict_ok and abs(lhs1 - 3) < 1e-12, f"200 random cases strict: {strict_ok}")
record("S5.1", "equality R R'' = 2 R'^2 in the scalar family", worst_scalar < 1e-9, f"max |ratio - 1| = {worst_scalar:.1e}")

# =====================================================================
# S5.2 oracle stopping point: continuous root, batch rule = grid argmin
# =====================================================================
bad_c, bad_g, n_inst = 0, 0, 0
for _ in range(300):
    d = int(rng.integers(1, 5))
    J0 = rpsd(d) + 0.1 * np.eye(d)
    IL = rpsd(d, int(rng.integers(1, d + 1)))
    W = rpsd(d) + 1e-3 * np.eye(d)
    lc = D(J0, IL, W, 0) * float(rng.uniform(0.001, 1.5))
    ns = root_D(lambda x: D(J0, IL, W, x), lc)
    F = lambda x: R(J0, IL, W, x) + lc * x
    grid = np.linspace(0, 3 * ns + 5, 4001)
    Fg = np.array([F(x) for x in grid])
    if F(ns) > Fg.min() + 1e-9 * abs(Fg.min()):
        bad_c += 1
    m = float(rng.uniform(0.5, 5))
    k = 0
    while R(J0, IL, W, k * m) - R(J0, IL, W, (k + 1) * m) >= lc * m:
        k += 1
    Fk = np.array([F(j * m) for j in range(k + 200)])
    if F(k * m) > Fk.min() + 1e-12 * abs(Fk.min()):
        bad_g += 1
    n_inst += 1
record("S5.2", "continuous oracle n* (Delta(n*) = lambda c) minimises F on a fine grid", bad_c == 0,
       f"failures {bad_c} of {n_inst}")
record("S5.2", "batch rule (stop at first batch with decrement < lambda c m) is the grid optimum", bad_g == 0,
       f"failures {bad_g} of {n_inst}")
# scalar closed form
bad = 0
for _ in range(200):
    a, b, v = rng.exponential(size=3)
    lc = float(rng.uniform(0.01, 2)) * v * b / a ** 2
    nf = max(0.0, (np.sqrt(v * b / lc) - a) / b)
    nr = root_D(lambda x: v * b / (a + b * x) ** 2, lc)
    bad += abs(nf - nr) > 1e-7 * max(1, nf)
record("S5.2", "scalar closed form n* = max(0, (sqrt(v b/(lambda c)) - a)/b)", bad == 0, f"failures {bad} of 200")

# =====================================================================
# S5.3 capture: run-level stop, per-gene stop, price of capture, nested panels, batch redesign
# =====================================================================
def rand_gene(d):
    J0 = rpsd(d) + 0.5 * np.eye(d)
    IL = rpsd(d) + 0.05 * np.eye(d)
    return J0, IL, np.eye(d)


bad_run, gap_pos, eq_bad, n_inst = 0, 0, 0, 0
for _ in range(100):
    G = int(rng.integers(2, 6))
    genes = [rand_gene(int(rng.integers(1, 4))) for _ in range(G)]
    w = rng.exponential(size=G)
    Wt = w.sum()
    lc = 0.3 * min(D(*g, 0) for g in genes)
    # run level
    Drun = lambda N: sum(w[i] / Wt * D(*genes[i], N * w[i] / Wt) for i in range(G))
    Ns = root_D(Drun, lc)
    Fcap = lambda N: sum(R(*genes[i], N * w[i] / Wt) for i in range(G)) + lc * N
    grid = np.linspace(0, 3 * Ns + 5, 3001)
    if Fcap(Ns) > min(Fcap(x) for x in grid) + 1e-9:
        bad_run += 1
    # free (per gene)
    nfree = [root_D(lambda x, g=g: D(*g, x), lc) for g in genes]
    Ffree = sum(R(*genes[i], nfree[i]) for i in range(G)) + lc * sum(nfree)
    gap_pos += Fcap(Ns) >= Ffree - 1e-9
    # weights proportional to the free optimum: capture equals free
    w2 = np.array(nfree) + 1e-12
    W2 = w2.sum()
    Drun2 = lambda N: sum(w2[i] / W2 * D(*genes[i], N * w2[i] / W2) for i in range(G))
    N2 = root_D(Drun2, lc)
    F2 = sum(R(*genes[i], N2 * w2[i] / W2) for i in range(G)) + lc * N2
    eq_bad += abs(F2 - Ffree) > 1e-7 * Ffree
    n_inst += 1
record("S5.3", "run-level stop: sum_g (w_g/W) Delta_g(N w_g/W) = lambda c minimises F_S", bad_run == 0,
       f"failures {bad_run} of {n_inst}")
record("S5.3", "capture objective >= free per-gene objective", gap_pos == n_inst, f"{gap_pos} of {n_inst}")
record("S5.3", "capture = free when w_g proportional to the free n_g*", eq_bad == 0, f"failures {eq_bad} of {n_inst}")

# price of capture, scalar family with a_g = 0: Cauchy-Schwarz ratio
bad, ratios = 0, []
for _ in range(200):
    G = int(rng.integers(2, 8))
    v, b, w = rng.exponential(size=(3, G))
    lc = float(rng.exponential())
    u = v / b
    Wt = w.sum()
    Ffree = 2 * np.sqrt(lc) * np.sqrt(u).sum()
    Fc = lambda N: (u * Wt / (w * N)).sum() + lc * N
    Nopt = np.sqrt((u * Wt / w).sum() / lc)
    Fcap = Fc(Nopt)
    pred = np.sqrt(Wt * (u / w).sum()) / np.sqrt(u).sum()
    grid = Nopt * np.linspace(0.2, 5, 5001)
    bad += (abs(Fcap / Ffree - pred) > 1e-9) or (min(Fc(x) for x in grid) < Fcap - 1e-9)
    ratios.append(pred)
record("S5.3", "price of capture (a_g = 0) = sqrt(W sum u_g/w_g) / sum sqrt(u_g) >= 1", bad == 0 and min(ratios) >= 1,
       f"failures {bad} of 200; ratio range {min(ratios):.4f} to {max(ratios):.4f}")
# example: price of capture with expression spread
u = np.ones(10)
for spread in [1, 10, 100]:
    w = np.logspace(0, np.log10(spread), 10)
    ex("S5.3", f"price of capture, 10 equal genes, weights spread {spread}x",
       f"{np.sqrt(w.sum() * (u / w).sum()) / np.sqrt(u).sum():.4f}")

# nested panels reach the free optimum
bad = 0
for _ in range(100):
    G = int(rng.integers(2, 7))
    nstar = rng.exponential(size=G) * 100
    nstar[rng.random(G) < 0.2] = 0
    w = rng.exponential(size=G)
    tau = nstar / w
    order = np.argsort(tau)
    counts = np.zeros(G)
    total, prev = 0.0, 0.0
    active = set(np.where(nstar > 0)[0])
    for v_ in np.unique(tau[nstar > 0]):
        Wd = w[list(active)].sum()
        m_j = (v_ - prev) * Wd
        for i in active:
            counts[i] += m_j * w[i] / Wd
        total += m_j
        prev = v_
        active = {i for i in active if tau[i] > v_ + 1e-12}
    bad += (np.abs(counts - nstar).max() > 1e-8 * max(1, nstar.max())) or abs(total - nstar.sum()) > 1e-8 * nstar.sum()
record("S5.3", "nested panels dropped in order of n_g*/w_g give exactly n_g*, total sum n_g*", bad == 0,
       f"failures {bad} of 100")

# myopic batch with redesign = family of knapsacks (S4.3 structure with incremental gains)
bad = 0
for _ in range(80):
    G = int(rng.integers(2, 7))
    genes = [rand_gene(int(rng.integers(1, 3))) for _ in range(G)]
    ncur = rng.exponential(size=G) * 5
    w = rng.integers(1, 6, size=G).astype(float)
    m = 10.0

    def V(S):
        if not S:
            return 0.0
        Ws = w[list(S)].sum()
        return sum(R(*genes[i], ncur[i]) - R(*genes[i], ncur[i] + m * w[i] / Ws) for i in S)

    subsets = [S for k in range(1, G + 1) for S in itertools.combinations(range(G), k)]
    best = max(V(S) for S in subsets)
    kp = 0.0
    for C in sorted({w[list(S)].sum() for S in subsets}):
        h = [R(*genes[i], ncur[i]) - R(*genes[i], ncur[i] + m * w[i] / C) for i in range(G)]
        kp = max(kp, max(sum(h[i] for i in S) for S in subsets if w[list(S)].sum() <= C))
    bad += abs(best - kp) > 1e-10 * max(1, best)
record("S5.3", "best next-batch panel value = max over capacities of knapsacks (incremental gains)", bad == 0,
       f"failures {bad} of 80")

# =====================================================================
# S5.4 first-order plug-in regret; Loewner sandwich from class ratios
# =====================================================================
bad_lw = 0
for _ in range(500):
    S, T = int(rng.integers(3, 8)), int(rng.integers(2, 6))
    M = rand_colstoch(S, T)
    U = tangent_basis(T)
    x = rng.dirichlet(np.ones(T))
    xh = rng.dirichlet(np.ones(T) * 20) * 0.5 + 0.5 * x
    p, ph = M @ x, M @ xh
    keep = p > 0
    r = p[keep] / ph[keep]
    I, Ih = fisher_linear(M, x, U), fisher_linear(M, xh, U)
    lo, hi = r.min(), r.max()
    e1 = np.linalg.eigvalsh(Ih - lo * I).min()
    e2 = np.linalg.eigvalsh(hi * I - Ih).min()
    th_r = xh / x
    med_ok = (ph[keep] / p[keep]).min() >= th_r.min() - 1e-12 and (ph[keep] / p[keep]).max() <= th_r.max() + 1e-12
    bad_lw += (e1 < -1e-9 * np.abs(I).max()) or (e2 < -1e-9 * np.abs(I).max()) or not med_ok
record("S5.4", "min_c(p_c/p^_c) I <= I^ <= max_c(p_c/p^_c) I; class ratios within isoform ratios", bad_lw == 0,
       f"failures {bad_lw} of 500")

# deterministic check of the bound with arbitrary multiplicative perturbations of the information
bad, rel = 0, []
for _ in range(400):
    d = int(rng.integers(1, 5))
    J0 = rpsd(d) + 0.3 * np.eye(d)
    IL = rpsd(d) + 0.01 * np.eye(d)
    W = np.eye(d)
    eps = float(rng.uniform(0.01, 0.5))
    E1 = rng.uniform(-1, 1, size=(d, d)); E1 = (E1 + E1.T) / 2
    E2 = rng.uniform(-1, 1, size=(d, d)); E2 = (E2 + E2.T) / 2
    s1 = np.linalg.cholesky(J0); s2 = np.linalg.cholesky(IL)
    J0h = s1 @ (np.eye(d) + eps * E1 / max(1, np.abs(np.linalg.eigvalsh(E1)).max())) @ s1.T
    ILh = s2 @ (np.eye(d) + eps * E2 / max(1, np.abs(np.linalg.eigvalsh(E2)).max())) @ s2.T
    lc = D(J0, IL, W, 0) * float(rng.uniform(0.01, 0.8))
    m = 1.0
    grid = np.arange(0, 4000) * m
    F = np.array([R(J0, IL, W, n) + lc * n for n in grid])
    Fh = np.array([R(J0h, ILh, W, n) + lc * n for n in grid])
    ks, kh = int(F.argmin()), int(Fh.argmin())
    Rt = np.array([R(J0, IL, W, n) for n in grid]); Rh = Fh - lc * grid
    a, b = (Rh / Rt).min(), (Rh / Rt).max()
    reg = F[kh] - F[ks]
    bound = max(0, 1 - a) * Rt[kh] + max(0, b - 1) * Rt[ks]
    bad += reg > bound + 1e-12
    rel.append(reg / F[ks])
rel = np.array(rel)
record("S5.4", "regret of the plug-in optimum <= (1-a) R(n^) + (b-1) R(n*), random perturbations", bad == 0,
       f"failures {bad} of 400; relative regret median {np.median(rel):.2e}, max {rel.max():.2e}")

# S5.4(e): Chernoff coverage of empirical class frequencies
worst_cov = 1.0
for _ in range(40):
    C = int(rng.integers(2, 8))
    p = rng.dirichlet(np.ones(C))
    p = 0.5 * p + 0.5 / C
    delta = 0.1
    N = int(rng.integers(200, 3000))
    eps = np.sqrt(3 * np.log(2 * C / delta) / (N * p.min()))
    if eps > 1:
        continue
    X = rng.multinomial(N, p, size=4000) / N
    cov = np.mean(np.abs(X / p - 1).max(1) <= eps)
    worst_cov = min(worst_cov, cov)
record("S5.4", "(e) Chernoff: P(max_c |p~_c/p_c - 1| <= eps) >= 1 - delta, delta = 0.1 (4000 draws each)",
       worst_cov >= 0.9, f"lowest coverage {worst_cov:.4f}")

# =====================================================================
# S5.5 second-order bound at the planned stopping point; scalar eta bound
# =====================================================================
bad, ratio_used = 0, []
for _ in range(1000):
    d = int(rng.integers(1, 5))
    J0 = rpsd(d) + 0.3 * np.eye(d)
    IL = rpsd(d) + 0.01 * np.eye(d)
    W = rpsd(d) + 1e-3 * np.eye(d)
    eps = float(rng.uniform(0.005, 0.4))
    P1 = np.diag(np.exp(rng.uniform(-eps, eps, size=d)))
    P2 = np.diag(np.exp(rng.uniform(-eps, eps, size=d)))
    J0h, ILh = P1 @ J0 @ P1, P2 @ IL @ P2
    lc = D(J0, IL, W, 0) * float(rng.uniform(0.01, 0.8))
    ns = root_D(lambda x: D(J0, IL, W, x), lc)
    nh = root_D(lambda x: D(J0h, ILh, W, x), lc)
    if nh == 0.0 or ns == 0.0:
        continue
    F = lambda x: R(J0, IL, W, x) + lc * x
    reg = F(nh) - F(ns)
    Dn = D(J0, IL, W, nh)
    e = abs(lc - Dn)
    if nh >= ns:
        bound = R(J0, IL, W, ns) * e * e / (2 * lc * Dn)
    else:
        bound = R(J0, IL, W, nh) * e * e / (2 * lc * Dn)
    bad += reg > bound * (1 + 1e-6) + 1e-14
    if bound > 0:
        ratio_used.append(reg / bound)
ratio_used = np.array(ratio_used)
record("S5.5", "second-order bound: regret <= R(min(n^, n*)) e^2/(2 lambda c Delta(n^)), e = |lambda c - Delta(n^)|",
       bad == 0, f"failures {bad} of {len(ratio_used)}; regret/bound median {np.median(ratio_used):.3f}, max {ratio_used.max():.3f}")

bad = 0
for _ in range(500):
    a, b, v = rng.exponential(size=3)
    eps = float(rng.uniform(0, 0.3))
    al, be = np.exp(rng.uniform(np.log(1 / (1 + eps)), np.log(1 + eps), size=2))
    n = float(rng.exponential(10))
    ratio = (be * b / (al * a + be * b * n) ** 2) / (b / (a + b * n) ** 2)
    rm, rp = 1 / (1 + eps), 1 + eps
    bad += not (rm / rp ** 2 - 1e-12 <= ratio <= rp / rm ** 2 + 1e-12)
record("S5.5", "scalar family: Delta^/Delta in [r-/r+^2, r+/r-^2] when a, b scale by factors in [r-, r+]", bad == 0,
       f"failures {bad} of 500")

# =====================================================================
# S5.6 Delta_1 (exact one-read value) versus Delta (derivative form)
# =====================================================================
def delta1(J, H, p, W):
    Ji = np.linalg.inv(J)
    M = Ji @ W @ Ji
    return float(sum(p[c] * (H[c] @ M @ H[c]) / (1 + H[c] @ Ji @ H[c]) for c in range(len(p))))


bad_order, bad_gap, qs, n_inst = 0, 0, [], 0
for name in GENES:
    Cm, B, eff, U = gene_setup(name)
    T = U.shape[0]
    for _ in range(25):
        th = rng.dirichlet(np.ones(T) * 2)
        p = B @ th
        keep = p > 0
        H, pk = (B @ U)[keep] / p[keep, None], p[keep]
        IL = fisher_linear(B, th, U)
        for nS in [10, 100, 1000]:
            J0 = np.eye(T - 1) + nS * fisher_short_theta(Cm, th, eff, U)
            W = np.eye(T - 1)
            lc = D(J0, IL, W, 0) * float(rng.uniform(0.02, 0.5))
            n_d = root_D(lambda x: D(J0, IL, W, x), lc)
            n_1 = root_D(lambda x: delta1(J0 + x * IL, H, pk, W), lc)
            F = lambda x: R(J0, IL, W, x) + lc * x
            Jn = J0 + n_1 * IL
            q = max(H[c] @ np.linalg.solve(Jn, H[c]) for c in range(len(pk)))
            bad_order += n_1 > n_d * (1 + 1e-9) + 1e-9
            bad_gap += F(n_1) - F(n_d) > q * q / 2 * R(J0, IL, W, n_1) * (1 + 1e-6) + 1e-14
            qs.append(q)
            n_inst += 1
record("S5.6", "Delta_1 rule stops no later than the Delta rule (toy genes, 30% full length)", bad_order == 0,
       f"failures {bad_order} of {n_inst}")
record("S5.6", "Fisher-cost gap of the two rules <= q^2 R(n_1)/2, q = max_c h_c' J^-1 h_c", bad_gap == 0,
       f"failures {bad_gap} of {n_inst}; q median {np.median(qs):.3g}, max {max(qs):.3g}")
# q equals (sd_t/theta_t)^2 for full-length reads
bad = 0
for _ in range(200):
    T = int(rng.integers(2, 6))
    U = tangent_basis(T)
    th = rng.dirichlet(np.ones(T))
    J = rpsd(T - 1) + 0.1 * np.eye(T - 1)
    H = U / th[:, None]
    q = np.array([H[t] @ np.linalg.solve(J, H[t]) for t in range(T)])
    sd = np.sqrt(np.diag(U @ np.linalg.solve(J, U.T)))
    bad += np.abs(q - (sd / th) ** 2).max() > 1e-9 * max(1, q.max())
record("S5.6", "full-length reads: q_t = (sd_t/theta_t)^2 in the working model", bad == 0, f"failures {bad} of 200")
ex("S5.6", "max sd/theta = 0.2 gives q = 0.04, Delta_1/Delta >= 1/1.04", f"{1 / 1.04:.4f}")

# =====================================================================
# S5.7 Bayes one-step-lookahead rule; stop set not closed; not optimal
# =====================================================================
def rho(a):
    a = np.asarray(a, float)
    a0 = a.sum()
    return float(np.sum(a * (a0 - a)) / (a0 ** 2 * (a0 + 1)))


def exact_next(a, m):
    """E[rho(a + x)], x ~ Dirichlet-multinomial(m, a), by enumeration."""
    a = np.asarray(a, float)
    T = len(a)
    from math import lgamma
    tot = 0.0
    for x in itertools.product(range(m + 1), repeat=T):
        if sum(x) != m:
            continue
        lp = lgamma(m + 1) - sum(lgamma(xi + 1) for xi in x) + lgamma(a.sum()) - lgamma(a.sum() + m) + \
            sum(lgamma(a[i] + x[i]) - lgamma(a[i]) for i in range(T))
        tot += np.exp(lp) * rho(a + np.array(x))
    return tot


bad = 0
for _ in range(100):
    T = int(rng.integers(2, 5))
    a = rng.exponential(size=T) * 5 + 0.2
    m = int(rng.integers(1, 6))
    closed = rho(a) * a.sum() / (a.sum() + m)
    bad += abs(exact_next(a, m) - closed) > 1e-10
record("S5.7", "Dirichlet, full-length: E[rho after m reads] = rho a0/(a0 + m) (exact enumeration)", bad == 0,
       f"failures {bad} of 100")
v10, v11 = rho([10, 1]) / 12, rho([10, 2]) / 13
record("S5.7", "stop set of the one-step rule is not closed: alpha = (10,1), m = 1",
       v11 > v10, f"one-read value {v10:.6g} at (10,1), {v11:.6g} at (10,2) after a read of isoform 2")
ex("S5.7", "one-read Bayes value at alpha (10,1)", f"{v10:.6g}")
ex("S5.7", "one-read Bayes value at alpha (10,2)", f"{v11:.6g}")


def dp_compare(alpha, lc, N):
    alpha = np.array(alpha, float)
    T = len(alpha)

    def states(n):
        if T == 2:
            return [(k, n - k) for k in range(n + 1)]
        return [(i, j, n - i - j) for i in range(n + 1) for j in range(n + 1 - i)]

    V, Vm, reach = {}, {}, 0
    for n in range(N, -1, -1):
        for x in states(n):
            a = alpha + np.array(x)
            r = rho(a)
            if n == N:
                V[x] = Vm[x] = r
                continue
            a0 = a.sum()
            cont = contm = lc
            for t in range(T):
                y = list(x); y[t] += 1; y = tuple(y)
                cont += a[t] / a0 * V[y]
                contm += a[t] / a0 * Vm[y]
            V[x] = min(r, cont)
            Vm[x] = contm if r / (a0 + 1) >= lc else r
    b0, a0 = rho(alpha), alpha.sum()
    fixed = min(b0 * a0 / (a0 + n) + lc * n for n in range(N + 1))
    x0 = tuple([0] * T)
    return V[x0], Vm[x0], fixed


worst_m, worst_f, tab = 0.0, 0.0, []
for alpha, lc, N in [((1, 1), 1e-3, 120), ((10, 1), 1e-3, 120), ((10, 1), 1e-4, 300), ((1, 1), 1e-4, 300),
                     ((3, 2, 4), 1e-3, 60), ((20, 1, 1), 1e-4, 80), ((1, 1, 1), 1e-4, 80)]:
    o, mo, fx = dp_compare(alpha, lc, N)
    worst_m, worst_f = max(worst_m, mo / o - 1), max(worst_f, fx / o - 1)
    ex("S5.7", f"alpha {alpha}, lambda c {lc:g}, horizon {N}: optimal / one-step / best fixed n",
       f"{o:.6g} / {mo:.6g} / {fx:.6g}")
record("S5.7", "exact DP: one-step rule is not optimal; sequential beats the best fixed n", worst_m > 0 and worst_f > 0,
       f"worst excess of one-step rule {worst_m:.2e}; worst excess of best fixed n {worst_f:.2e}")

# Gaussian working model: the one-read value can rise after an observed read
rng2 = np.random.default_rng(3)
found = None
for _ in range(5000):
    T = int(rng2.integers(3, 5))
    U = tangent_basis(T)
    Bm = rng2.random((T + 1, T)) * (rng2.random((T + 1, T)) < 0.7)
    Bm[0] += 1e-3
    Bm /= Bm.sum(0)
    th = rng2.dirichlet(np.ones(T))
    p = Bm @ th
    keep = p > 1e-6
    p, H = p[keep], (Bm @ U)[keep] / p[keep, None]
    X = rng2.normal(size=(T - 1, T - 1))
    J = X @ X.T * rng2.exponential(3) + 0.1 * np.eye(T - 1)
    base = delta1(J, H, p, np.eye(T - 1))
    for c in range(len(p)):
        new = delta1(J + np.outer(H[c], H[c]), H, p, np.eye(T - 1))
        if new > 1.05 * base:
            found = (T, c, base, new)
            ex("S5.7", "working-model instance: B", np.array2string(Bm, precision=6, separator=",").replace("\n", ""))
            ex("S5.7", "working-model instance: theta", np.array2string(th, precision=6, separator=","))
            ex("S5.7", "working-model instance: J", np.array2string(J, precision=6, separator=",").replace("\n", ""))
            ex("S5.7", "working-model instance: Delta_1 before, after", f"{base:.6g}, {new:.6g}")
            break
    if found:
        break
record("S5.7", "working model, W = I: one-read value rises after one observed read", found is not None,
       f"T = {found[0]}, value {found[2]:.4g} -> {found[3]:.4g} after a read in class {found[1]}" if found else "none")

# =====================================================================
# S5.8 adaptive sampling: Dinkelbach threshold rule
# =====================================================================
bad = 0
for _ in range(300):
    G = int(rng.integers(1, 9))
    pi = rng.dirichlet(np.ones(G))
    v = rng.exponential(size=G)
    t = rng.uniform(0.5, 5, size=G)
    t0 = float(rng.uniform(0.1, 2))
    best = max(((pi * a * v).sum() / (t0 + (pi * a * t).sum()), a)
               for a in [np.array(z) for z in itertools.product([0, 1], repeat=G)])[0]
    lo, hi = 0.0, (v / t).max() + 1
    for _ in range(200):
        r = 0.5 * (lo + hi)
        if (pi * np.maximum(v - r * t, 0)).sum() - r * t0 > 0:
            lo = r
        else:
            hi = r
    a = (v / t >= lo).astype(float)
    rate = (pi * a * v).sum() / (t0 + (pi * a * t).sum())
    bad += abs(rate - best) > 1e-9 * max(1, best) or abs(lo - best) > 1e-8 * max(1, best)
bad8 = 0
for _ in range(300):
    K = 200
    r = np.sort(rng.exponential(size=K))[::-1]
    lam = float(rng.uniform(0, 2))
    G = np.concatenate([[0.0], np.cumsum(r - lam)])
    below = np.where(r < lam)[0]
    Tstar = below[0] if len(below) else K
    bad8 += G[Tstar] < G.max() - 1e-12
record("S5.8", "(c) for nonincreasing r*, stopping at the first r* < lambda' maximises the integral (step functions)",
       bad8 == 0, f"failures {bad8} of 300")
record("S5.8", "accept iff v_g/t_g >= r*, r* root of sum pi_g (v_g - r t_g)_+ = r t0 (brute force over accept sets)",
       bad == 0, f"failures {bad} of 300")

# =====================================================================
# S2.8 counterexample (squared error, W = I)
# =====================================================================
def fW(J):
    return float(np.trace(np.linalg.inv(J)))


rng3 = np.random.default_rng(11)
cnt, worst = 0, (np.inf, None)
for _ in range(20000):
    T = int(rng3.integers(2, 6))
    U = tangent_basis(T)
    d = T - 1
    C = int(rng3.integers(2, T + 3))
    Bm = rng3.random((C, T)) * (rng3.random((C, T)) < 0.6)
    Bm[0] += 1e-3
    Bm /= Bm.sum(0)
    th = rng3.dirichlet(np.ones(T) * rng3.choice([0.3, 1, 3]))
    p = Bm @ th
    keep = p > 1e-4
    p, H = p[keep], (Bm @ U)[keep] / p[keep, None]
    X = rng3.normal(size=(d, int(rng3.integers(1, d + 1))))
    J = X @ X.T * rng3.exponential(1) + (1e-3 + rng3.exponential(0.1)) * np.eye(d)
    f0 = fW(J)
    f1 = sum(p[c] * fW(J + np.outer(H[c], H[c])) for c in range(len(p)))
    f2 = sum(p[c] * p[e] * fW(J + np.outer(H[c], H[c]) + np.outer(H[e], H[e]))
             for c in range(len(p)) for e in range(len(p)))
    s = (f0 - 2 * f1 + f2) / f0
    cnt += s < -1e-9
    if s < worst[0]:
        worst = (s, (Bm, th, J, f0, f1, f2))
s, (Bm, th, J, f0, f1, f2) = worst
record("S2.8", "REFUTED: E tr((J0+S_n)^-1) not discretely convex at n = 0 (W = I, random class matrix)",
       cnt > 0, f"{cnt} of 20000 random instances violate; worst f0 - 2 f1 + f2 = {f0 - 2 * f1 + f2:.6g} "
                f"(relative {s:.4f})")
def full(x):
    return repr(np.asarray(x).tolist())


ex("S2.8", "counterexample B (rows = classes), full precision", full(Bm))
ex("S2.8", "counterexample theta, full precision", full(th))
ex("S2.8", "counterexample J0 (tangent coordinates, U from genemodel.tangent_basis), full precision", full(J))
ex("S2.8", "counterexample condition number of J0", f"{np.linalg.cond(J):.4g}")
ex("S2.8", "counterexample R0, E R1, E R2 (full-precision inputs)", f"{f0:.10g}, {f1:.10g}, {f2:.10g}")
ex("S2.8", "counterexample second difference (full-precision inputs)", f"{f0 - 2 * f1 + f2:.10g}")
# the same values from the inputs rounded to 6 decimals, to show which digits are stable
Br, thr, Jr = np.round(Bm, 6), np.round(th, 6), np.round(J, 6)
U4 = tangent_basis(len(thr))
pr = Br @ thr
kr = pr > 1e-4
Hr = (Br @ U4)[kr] / pr[kr, None]
pr = pr[kr]
g0 = fW(Jr)
g1 = sum(pr[c] * fW(Jr + np.outer(Hr[c], Hr[c])) for c in range(len(pr)))
g2 = sum(pr[c] * pr[e] * fW(Jr + np.outer(Hr[c], Hr[c]) + np.outer(Hr[e], Hr[e])) for c in range(len(pr)) for e in range(len(pr)))
ex("S2.8", "counterexample R0, E R1, E R2 (inputs rounded to 6 decimals)", f"{g0:.10g}, {g1:.10g}, {g2:.10g}")
record("S2.8", "counterexample is stable: second difference < -8.9 with full and with 6-decimal inputs",
       f0 - 2 * f1 + f2 < -8.9 and g0 - 2 * g1 + g2 < -8.9,
       f"{f0 - 2 * f1 + f2:.6f} (full), {g0 - 2 * g1 + g2:.6f} (rounded inputs); cond(J0) = {np.linalg.cond(J):.4g}")

# =====================================================================
# S5.1c run-level shape lemma: R_S(N) = sum_g R_g(N s_g) has R_S R_S'' >= 2 R_S'^2
# (separate generator, so the draws of the other checks do not change)
# =====================================================================
rng4 = np.random.default_rng(20261210 + 51)
worst_run, bad_int = np.inf, 0
for _ in range(2000):
    G = int(rng4.integers(1, 7))
    gs = []
    for _g in range(G):
        d = int(rng4.integers(1, 5))
        X = rng4.normal(size=(d, d)); J0 = X @ X.T + 1e-2 * np.eye(d)
        Y = rng4.normal(size=(d, int(rng4.integers(1, d + 1)))); IL = Y @ Y.T
        Z = rng4.normal(size=(d, int(rng4.integers(1, d + 1)))); W = Z @ Z.T
        gs.append((J0, IL, W))
    s = rng4.dirichlet(np.ones(G))
    RS = lambda N: sum(R(*gs[i], N * s[i]) for i in range(G))
    DS = lambda N: sum(s[i] * D(*gs[i], N * s[i]) for i in range(G))
    D2S = lambda N: sum(s[i] ** 2 * D2(*gs[i], N * s[i]) for i in range(G))
    N = float(rng4.exponential(20))
    if DS(N) > 1e-12 * RS(N):
        worst_run = min(worst_run, RS(N) * D2S(N) / (2 * DS(N) ** 2))
    N2 = N + float(rng4.exponential(20))
    if DS(N2) > 0:
        bad_int += 1 / DS(N2) - 1 / DS(N) < 2 * (N2 - N) / RS(N) * (1 - 1e-9)
record("S5.1c", "run level: R_S R_S'' >= 2 R_S'^2 for R_S(N) = sum_g R_g(N s_g), 2000 random panels",
       worst_run >= 1 - 1e-9, f"min R_S R_S''/(2 R_S'^2) = {worst_run:.12f}")
record("S5.1c", "run level: 1/Delta_S(N2) - 1/Delta_S(N1) >= 2 (N2 - N1)/R_S(N1)", bad_int == 0,
       f"failures {bad_int} of 2000")

# =====================================================================
# Simulation of the sequential plug-in rule on toy genes (S5.4 / S5.5 in practice)
# =====================================================================
def mle_theta(xs, xl, Cm, B, eff, iters=60, pc=0.5, th0=None, tol=1e-9):
    """MAP of theta (Dirichlet(1 + pc) prior) from short-read class counts xs and long-read class counts xl."""
    T = B.shape[1]
    th = np.ones(T) / T if th0 is None else th0.copy()
    NS = xs.sum()
    for _ in range(iters):
        phi = phi_from_theta(th, eff)
        ps = Cm @ phi
        a = phi * (Cm.T @ np.where(ps > 0, xs / np.maximum(ps, 1e-300), 0))
        pl = B @ th
        b = th * (B.T @ np.where(pl > 0, xl / np.maximum(pl, 1e-300), 0))
        tot = a + b + pc
        # M-step for the length-biased short-read part: fixed point for theta
        th_new = th
        for _ in range(3):
            Lb = eff @ th_new
            denom = NS * eff / Lb
            lo, hi = -denom.min() + 1e-12, tot.sum() + 1e6
            for _ in range(60):
                mu = 0.5 * (lo + hi)
                if (tot / (mu + denom)).sum() > 1:
                    lo = mu
                else:
                    hi = mu
            th_new = tot / (hi + denom)
            th_new /= th_new.sum()
        done = np.abs(th_new - th).max() < tol
        th = th_new
        if done:
            break
    return th


def info(th, Cm, B, eff, U, nS, lam0):
    J0 = lam0 * np.eye(U.shape[1]) + nS * fisher_short_theta(Cm, th, eff, U)
    return J0, fisher_linear(B, th, U)


sim_rows = []
reps = int(os.environ.get('STOP_REPS', 40))
fail_bound = 0
for name in ["alt5", "alt3", "cassette", "three", "combo"]:
    Cm, B, eff, U = gene_setup(name)
    T = U.shape[0]
    W = np.eye(T - 1)
    for nS in [300, 3000, 30000]:
        for target in [40, 400]:
            regs, sds, bnd = [], [], []
            for rep in range(reps):
                th = rng.dirichlet(np.ones(T) * 3)
                J0, IL = info(th, Cm, B, eff, U, nS, 1.0)
                lc = D(J0, IL, W, target)
                m = max(1, target // 10)
                ps = Cm @ phi_from_theta(th, eff)
                xs = rng.multinomial(nS, ps / ps.sum()).astype(float)
                pl = B @ th
                pl = pl / pl.sum()
                xl = np.zeros(len(pl))
                k, est, thh = 0, [], None
                F = lambda n: R(J0, IL, W, n) + lc * n
                ks = 0
                while R(J0, IL, W, ks * m) - R(J0, IL, W, (ks + 1) * m) >= lc * m:
                    ks += 1
                while True:
                    thh = mle_theta(xs, xl, Cm, B, eff, th0=thh)
                    J0h, ILh = info(thh, Cm, B, eff, U, nS, 1.0)
                    est.append((J0h, ILh))
                    if R(J0h, ILh, W, k * m) - R(J0h, ILh, W, (k + 1) * m) < lc * m or k > 40 * max(1, ks) + 200:
                        break
                    xl += rng.multinomial(m, pl)
                    k += 1
                reg = F(k * m) - F(ks * m)
                Fs = F(ks * m)
                # first-order bound with the realised a, b of the estimate used by the proof
                use = est[-1] if k <= ks else est[-2]
                grid = np.arange(0, max(k, ks) + 2) * m
                rat = np.array([R(*use, W, n) / R(J0, IL, W, n) for n in grid])
                a_, b_ = rat.min(), rat.max()
                bound = max(0, 1 - a_) * R(J0, IL, W, k * m) + max(0, b_ - 1) * R(J0, IL, W, ks * m)
                fail_bound += reg > bound + 1e-12 * Fs
                Jf = J0 + k * m * IL
                sd = np.sqrt(np.diag(U @ np.linalg.solve(Jf, U.T)))
                regs.append(reg / Fs)
                sds.append((sd / th).max())
                bnd.append(bound / Fs)
            regs, sds, bnd = map(np.array, (regs, sds, bnd))
            sim_rows.append((name, nS, target, float(np.mean(regs)), float(np.quantile(regs, 0.9)),
                             float(np.median(sds)), float(np.mean(sds < 0.2)), float(np.median(bnd))))
            print(f"  sim {name:8s} nS={nS:6d} target={target:4d}: mean rel regret {np.mean(regs):.2e}, "
                  f"q90 {np.quantile(regs, .9):.2e}, median max sd/theta {np.median(sds):.3f}, "
                  f"in regime {np.mean(sds < .2):.2f}, median first-order bound {np.median(bnd):.2e}", flush=True)
record("S5.4", "sequential plug-in on toy genes: realised regret <= first-order bound in every run", fail_bound == 0,
       f"failures {fail_bound} of {len(sim_rows) * reps}")
with open(os.path.join(OUT, "stopping_sim.tsv"), "w") as fh:
    fh.write("gene\tn_short\ttarget_long_reads\tmean_rel_regret\tq90_rel_regret\tmedian_max_sd_over_theta"
             "\tfrac_in_regime_0.2\tmedian_first_order_bound\n")
    for r_ in sim_rows:
        fh.write("\t".join(str(x) if isinstance(x, (str, int)) else f"{x:.4g}" for x in r_) + "\n")

with open(os.path.join(OUT, "stopping_checks.tsv"), "w") as fh:
    fh.write("statement\tcheck\tresult\tdetail\n")
    for r_ in rows:
        fh.write("\t".join(r_) + "\n")
with open(os.path.join(OUT, "stopping_examples.tsv"), "w") as fh:
    fh.write("statement\tquantity\tvalue\n")
    for r_ in examples:
        fh.write("\t".join(r_) + "\n")
n_fail = sum(r_[2] == "FAIL" for r_ in rows)
print(f"{len(rows) - n_fail} of {len(rows)} checks pass")
sys.exit(1 if n_fail else 0)
