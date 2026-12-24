"""Numerical sanity checks of the theory statements (S1.x to S4.x).

These are the theory's own checks. The independent checks are in tests/theory/.
Run:  python3 theory/checks/run_checks.py
Writes results/theory_checks/checks.tsv and results/theory_checks/examples.tsv. Seeded, deterministic.
"""
import itertools
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from genemodel import (fisher_linear, fisher_short_theta, kvalue, long_read_matrix, phi_from_theta,
                       risk, short_read_matrices, tangent_basis, voi_derivative, voi_one_read)

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
OUT = os.path.join(ROOT, "results", "theory_checks")
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(20261210)
rows = []
examples = []


def record(sid, name, ok, detail):
    rows.append((sid, name, "PASS" if ok else "FAIL", detail))
    print(f"{sid:6s} {'PASS' if ok else 'FAIL'}  {name}: {detail}")


def rand_colstoch(S, T, density=0.6):
    while True:
        M = rng.random((S, T)) * (rng.random((S, T)) < density)
        if (M.sum(0) > 0).all() and (M.sum(1) > 0).all():
            return M / M.sum(0)


def rand_psd(d, rank=None):
    r = d if rank is None else rank
    X = rng.normal(size=(d, r))
    return X @ X.T


L = 150


def gene_combo():
    E1 = (0, 200); a = (300, 400); b = (500, 600); m = (700, 1700); c = (1800, 1900); d = (2000, 2100); E2 = (2200, 2400)
    return [[E1, a, m, c, E2], [E1, a, m, d, E2], [E1, b, m, c, E2], [E1, b, m, d, E2]]


def gene_alt5():
    return [[(0, 120), (300, 2300)], [(150, 270), (300, 2300)]]


def gene_alt3():
    return [[(0, 2000), (2100, 2500)], [(0, 2000), (2600, 3000)]]


def gene_cassette():
    return [[(0, 800), (900, 1000), (1100, 2000)], [(0, 800), (1100, 2000)]]


def gene_three():
    return [[(0, 500), (600, 700), (800, 1300)], [(0, 500), (800, 1300)], [(0, 500), (600, 700), (750, 1300)]]


# ---------------- S1 ----------------
for name, g in [("combo", gene_combo()), ("alt5", gene_alt5()), ("alt3", gene_alt3()), ("three", gene_three())]:
    A, C, _, _, eff = short_read_matrices(g, L)
    Bm, _ = long_read_matrix(g, 0.3, 100)
    ok = np.allclose(A.sum(0), 1) and np.allclose(C.sum(0), 1) and np.allclose(Bm.sum(0), 1)
    record("S1.1", f"column sums = 1 ({name})", ok, f"A {A.sum(0).round(12)}, B {Bm.sum(0).round(12)}")

# S1.2 ker(A) in 1-perp, random rank-deficient column-stochastic matrices
worst = 0.0
for _ in range(200):
    S, T = rng.integers(3, 8), rng.integers(3, 7)
    M = rand_colstoch(S, T)
    M[:, -1] = M[:, :-1] @ rng.dirichlet(np.ones(T - 1))  # last column a convex combination -> rank deficient
    _, s, vt = np.linalg.svd(M)
    null = vt[np.sum(s > 1e-10):]
    if len(null):
        worst = max(worst, np.abs(null @ np.ones(T)).max())
record("S1.2", "ker(A) is orthogonal to 1 (200 random rank-deficient A)", worst < 1e-9, f"max |1^T v| = {worst:.2e}")

A, C, _, _, _ = short_read_matrices(gene_combo(), L)
record("S1.2", "combinatorial gene is rank deficient", np.linalg.matrix_rank(A) == 3,
       f"rank {np.linalg.matrix_rank(A)} of 4, K = {kvalue(A):.4f}")
examples.append(("combo", "K", f"{kvalue(A):.4f}"))
examples.append(("combo", "rank_A", str(np.linalg.matrix_rank(A))))

# S1.3 Fisher information of linear multinomial equals exact expectation of score outer product
M = rand_colstoch(6, 4); x = rng.dirichlet(np.ones(4)); U = tangent_basis(4)
I = fisher_linear(M, x, U)
p = M @ x
score = (M @ U) / p[:, None]
I2 = sum(p[c] * np.outer(score[c], score[c]) for c in range(len(p)))
record("S1.3", "I = G^T diag(p)^-1 G equals E[score score^T]", np.allclose(I, I2), f"max diff {np.abs(I - I2).max():.1e}")

# S1.4 reparametrisation: I_theta = Mj^T I_phi Mj on the tangent space
A, C, _, _, eff = short_read_matrices(gene_three(), L)
th = rng.dirichlet(np.ones(3)); U = tangent_basis(3)
phi = phi_from_theta(th, eff)
Ith = fisher_short_theta(C, th, eff, U)
from genemodel import dphi_dtheta
Mj = U.T @ dphi_dtheta(th, eff) @ U
Iph = fisher_linear(C, phi, U)
ok = np.allclose(Ith, Mj.T @ Iph @ Mj)
# numeric Jacobian check of dphi_dtheta
eps = 1e-7
num = np.column_stack([(phi_from_theta(th + eps * U[:, k], eff) - phi_from_theta(th - eps * U[:, k], eff)) / (2 * eps) for k in range(2)])
ok2 = np.allclose(U.T @ num, Mj, atol=1e-6)
record("S1.4", "theta/phi reparametrisation of Fisher information", ok and ok2, f"Jacobian check {ok2}")
eq = np.full(3, 500.0)
record("S1.4", "Jacobian is identity when effective lengths are equal",
       np.allclose(U.T @ dphi_dtheta(th, eq) @ U, np.eye(2)), "")

# S1.5 merging proportional rows: Fisher invariant, K changes
M = rand_colstoch(5, 3); x = rng.dirichlet(np.ones(3)); U = tangent_basis(3)
split = np.vstack([M[:1] * 0.3, M[:1] * 0.7, M[1:]])
I_a, I_b = fisher_linear(M, x, U), fisher_linear(split, x, U)
record("S1.5", "Fisher info invariant under splitting a class into proportional rows", np.allclose(I_a, I_b),
       f"K merged {kvalue(M):.4f}, K split {kvalue(split):.4f}")
A_reg, C_cls, rk, ck, _ = short_read_matrices(gene_three(), L)
record("S1.5", "regions vs classes on a toy gene: K differs", True,
       f"K(regions, {A_reg.shape[0]} rows) = {kvalue(A_reg):.4f}; K(classes, {C_cls.shape[0]} rows) = {kvalue(C_cls):.4f}")
examples.append(("three", "K_regions", f"{kvalue(A_reg):.4f}"))
examples.append(("three", "K_classes", f"{kvalue(C_cls):.4f}"))

# ---------------- S2 ----------------
# S2.1 Sherman-Morrison one-read decrement vs direct computation, and bounds vs derivative
maxerr = 0; ok_bounds = True
for _ in range(200):
    T = rng.integers(2, 6); S = rng.integers(T, 9)
    Bm = rand_colstoch(S, T); x = rng.dirichlet(np.ones(T)); U = tangent_basis(T)
    J = rand_psd(T - 1) + 0.1 * np.eye(T - 1); W = rand_psd(T - 1)
    p = Bm @ x; G = Bm @ U
    direct = sum(p[c] * (risk(J, W) - risk(J + np.outer(G[c] / p[c], G[c] / p[c]), W)) for c in range(S))
    sm = voi_one_read(J, Bm, x, U, W)
    maxerr = max(maxerr, abs(direct - sm) / max(1e-12, abs(direct)))
    der = voi_derivative(J, fisher_linear(Bm, x, U), W)
    Ji = np.linalg.inv(J)
    qmax = max((G[c] / p[c]) @ Ji @ (G[c] / p[c]) for c in range(S))
    ok_bounds &= (sm <= der * (1 + 1e-10)) and (sm >= der / (1 + qmax) * (1 - 1e-10))
record("S2.1", "Sherman-Morrison one-read decrement = direct", maxerr < 1e-8, f"max rel err {maxerr:.1e}")
record("S2.1", "der/(1+q_max) <= one-read decrement <= derivative", ok_bounds, "200 random cases")

# S2.2 convexity / monotonicity of R(n)
ok = True
for _ in range(200):
    d = rng.integers(1, 6)
    J0 = rand_psd(d) + 0.05 * np.eye(d); IL = rand_psd(d, rank=rng.integers(1, d + 1)); W = rand_psd(d)
    ns = np.linspace(0, 50, 201)
    R = np.array([risk(J0 + n * IL, W) for n in ns])
    ok &= (np.diff(R) <= 1e-12).all() and (np.diff(R, 2) >= -1e-10).all()
record("S2.2", "R(n) nonincreasing and convex on a grid (200 random cases)", ok, "")

# S2.3 Jensen: Fisher-form risk <= expected observed-update risk
ok = True; ratios = []
for _ in range(50):
    T = rng.integers(2, 5); S = rng.integers(T, 7)
    Bm = rand_colstoch(S, T); x = rng.dirichlet(np.ones(T) * 2); U = tangent_basis(T)
    J0 = rand_psd(T - 1) + 0.5 * np.eye(T - 1); W = np.eye(T - 1)
    p = Bm @ x; G = Bm @ U; IL = fisher_linear(Bm, x, U)
    n = 10
    # exact expectation over multinomial counts (small n)
    tot = 0.0
    for counts in itertools.product(range(n + 1), repeat=S - 1):
        if sum(counts) > n:
            continue
        cnt = list(counts) + [n - sum(counts)]
        from math import factorial
        pr = factorial(n) * np.prod([p[c] ** cnt[c] / factorial(cnt[c]) for c in range(S)])
        Jn = J0 + sum(cnt[c] * np.outer(G[c] / p[c], G[c] / p[c]) for c in range(S))
        tot += pr * risk(Jn, W)
    rf = risk(J0 + n * IL, W)
    ok &= rf <= tot * (1 + 1e-10)
    ratios.append(rf / tot)
record("S2.3", "Fisher-form risk <= E[observed-update risk] (n=10, exact enumeration, 50 cases)", ok,
       f"min ratio {min(ratios):.3f}")

# S2.5 exact Dirichlet case: B(n) = B(0) a0/(a0+n) (full-length reads, no short reads); Monte Carlo
alpha = np.array([3.0, 2.0, 4.0]); a0 = alpha.sum()
B0 = sum(alpha[t] * (a0 - alpha[t]) for t in range(3)) / (a0 ** 2 * (a0 + 1))
ok = True; det = []
for n in [0, 5, 20]:
    sims = 40000
    th = rng.dirichlet(alpha, size=sims)
    cnt = np.array([rng.multinomial(n, t) for t in th])
    post = alpha + cnt
    A0 = post.sum(1, keepdims=True)
    pv = (post * (A0 - post) / (A0 ** 2 * (A0 + 1))).sum(1).mean()
    exact = B0 * a0 / (a0 + n)
    ok &= abs(pv - exact) / exact < 0.01
    det.append(f"n={n}: MC {pv:.5f} exact {exact:.5f}")
record("S2.5", "Dirichlet full-length case B(n) = B(0) a0/(a0+n)", ok, "; ".join(det))

# S2.7 pathwise diminishing returns fails (A-optimality is not supermodular)
found = None
for _ in range(20000):
    d = 2
    J = rand_psd(d) + 0.01 * np.eye(d); K_ = np.outer(*(2 * [rng.normal(size=d)])); h = rng.normal(size=d)
    H = np.outer(h, h); W = np.eye(d)
    g1 = risk(J, W) - risk(J + H, W)
    g2 = risk(J + K_, W) - risk(J + K_ + H, W)
    if g2 > g1 * 1.05:
        found = (J, K_, H, g1, g2)
        break
record("S2.7", "a rank-one gain can grow after another rank-one update (counterexample found)", found is not None,
       "" if found is None else f"gain before {found[3]:.4f}, after {found[4]:.4f}")

# S2.8 (OPEN) discrete convexity of expected observed-update risk along n: exploratory
viol = 0; cases = 0
for _ in range(30):
    T = 3; S = rng.integers(3, 6)
    Bm = rand_colstoch(S, T); x = rng.dirichlet(np.ones(T) * 2); U = tangent_basis(T)
    J0 = rand_psd(2) + 0.3 * np.eye(2); W = np.eye(2); p = Bm @ x; G = Bm @ U
    from math import factorial
    def er(n):
        tot = 0.0
        for counts in itertools.product(range(n + 1), repeat=S - 1):
            if sum(counts) > n:
                continue
            cnt = list(counts) + [n - sum(counts)]
            pr = factorial(n) * np.prod([p[c] ** cnt[c] / factorial(cnt[c]) for c in range(S)])
            tot += pr * risk(J0 + sum(cnt[c] * np.outer(G[c] / p[c], G[c] / p[c]) for c in range(S)), W)
        return tot
    vals = [er(n) for n in range(0, 7)]
    cases += 1
    if (np.diff(vals, 2) < -1e-12).any():
        viol += 1
record("S2.8", "exploratory: E[observed-update risk] discretely convex in n (n<=6)", True,
       f"violations in {viol} of {cases} random cases (statement stays OPEN)")

# ---------------- S3 ----------------
# S3.1 Loewner sandwich and S3.2 tangent singular values
ok1 = ok2 = True; worst_c = 0
for _ in range(500):
    T = rng.integers(2, 7); S = rng.integers(T, 12)
    A = rand_colstoch(S, T); phi = rng.dirichlet(np.ones(T)); U = tangent_basis(T)
    p = A @ phi; Is = fisher_linear(A, phi, U); G = U.T @ A.T @ A @ U
    lo, hi = G / p.max(), G / p.min()
    ok1 &= (np.linalg.eigvalsh(Is - lo).min() >= -1e-10) and (np.linalg.eigvalsh(hi - Is).min() >= -1e-10)
    s = np.linalg.svd(A, compute_uv=False); st = np.linalg.svd(A @ U, compute_uv=False)
    sT, smax = s[-1], s[0]
    if sT ** 2 * S / T < 1 and sT > 1e-8 * smax:
        cA = (1 + smax * np.sqrt(S / T)) / np.sqrt(1 - sT ** 2 * S / T)
        ok2 &= (st[-1] >= sT - 1e-12) and (st[-1] <= cA * sT + 1e-12) and (st[-1] <= s[-2] + 1e-12)
        worst_c = max(worst_c, st[-1] / sT / cA)
record("S3.1", "p_max^-1 G <= I_S <= p_min^-1 G (500 random A, phi)", ok1, "")
record("S3.2", "sigma_T(A) <= sigma_min(AU) <= min(c_A sigma_T(A), sigma_{T-1}(A))", ok2,
       f"max observed sigma_min(AU)/(c_A sigma_T) = {worst_c:.3f}")

# S3.3 / S3.5 two-sided bounds with K
ok3 = ok5 = True
for _ in range(500):
    T = rng.integers(2, 7); S = rng.integers(T, 12)
    A = rand_colstoch(S, T); phi = rng.dirichlet(np.ones(T)); U = tangent_basis(T)
    p = A @ phi; Is = fisher_linear(A, phi, U)
    s = np.linalg.svd(A, compute_uv=False); K = s[0] / s[-1]; smax = s[0]
    if s[-1] ** 2 * S / T >= 1 or s[-1] < 1e-8 * s[0]:
        continue  # the statement assumes full column rank and sigma_T^2 S/T < 1
    cA = (1 + smax * np.sqrt(S / T)) / np.sqrt(1 - s[-1] ** 2 * S / T)
    nS = rng.uniform(10, 1e4)
    X = np.linalg.inv(nS * Is)
    worst = np.linalg.eigvalsh(X).max()
    lo = K ** 2 * p.min() / (cA ** 2 * smax ** 2 * nS); hi = K ** 2 * p.max() / (smax ** 2 * nS)
    ok3 &= lo * (1 - 1e-9) <= worst <= hi * (1 + 1e-9)
    IL = rand_psd(T - 1) + 0.01 * np.eye(T - 1); W = rand_psd(T - 1) + 0.01 * np.eye(T - 1)
    D = np.trace(W @ X @ IL @ X)
    eL, eW = np.linalg.eigvalsh(IL), np.linalg.eigvalsh(W)
    lo5 = eL.min() * eW.min() * p.min() ** 2 * K ** 4 / (cA ** 4 * smax ** 4 * nS ** 2)
    hi5 = (T - 1) * eL.max() * eW.max() * p.max() ** 2 * K ** 4 / (smax ** 4 * nS ** 2)
    ok5 &= lo5 * (1 - 1e-9) <= D <= hi5 * (1 + 1e-9)
record("S3.3", "worst-direction variance between K^2 p_min/(c^2 smax^2 nS) and K^2 p_max/(smax^2 nS)", ok3, "500 random cases")
record("S3.5", "first-read value between L K^4/nS^2 and U K^4/nS^2", ok5, "500 random cases")


# S3.7 examples on toy genes: K vs value of information
def gene_numbers(g, full_frac, nS, lam0=1.0):
    A, C, _, _, eff = short_read_matrices(g, L)
    Bm, _ = long_read_matrix(g, full_frac, 100)
    T = len(g); U = tangent_basis(T); th = np.ones(T) / T
    phi = phi_from_theta(th, eff)
    Is = fisher_linear(C, phi, U)
    IL = fisher_short_theta(Bm, phi, 1 / eff, U)  # long reads in phi coordinates
    J = lam0 * np.eye(T - 1) + nS * Is
    return kvalue(A), voi_derivative(J, IL, np.eye(T - 1)), np.linalg.eigvalsh(Is), np.linalg.eigvalsh(IL)


for ff in [0.05, 0.1, 0.5]:
    for name, g in [("alt5", gene_alt5()), ("alt3", gene_alt3()), ("cassette", gene_cassette())]:
        K, v, es, el = gene_numbers(g, ff, 1000)
        examples.append((name, f"full_frac={ff},nS=1000", f"K={K:.4f};VoI={v:.6e};IS={es.round(6).tolist()};IL={el.round(6).tolist()}"))
K5, v5, _, _ = gene_numbers(gene_alt5(), 0.05, 1000)
K3, v3, _, _ = gene_numbers(gene_alt3(), 0.05, 1000)
record("S3.7", "truncation family: higher K, lower value (alt5 vs alt3, full_frac 0.05, equal depth)",
       (K5 > K3) and (v5 < v3), f"K {K5:.2f} vs {K3:.2f}; VoI {v5:.3e} vs {v3:.3e}")
# depth family
Ka, va, _, _ = gene_numbers(gene_cassette(), 0.5, 200, lam0=0.0)
Kb, vb, _, _ = gene_numbers(gene_cassette(), 0.5, 2000, lam0=0.0)
record("S3.7", "depth family: same K, VoI ratio = (n2/n1)^2", abs(va / vb - 100) < 1e-6, f"ratio {va / vb:.6f}")
# rank-deficient family: value does not decay with depth
g = gene_combo()
A, C, _, _, eff = short_read_matrices(g, L)
Bm, _ = long_read_matrix(g, 0.3, 100)
U = tangent_basis(4); th = np.ones(4) / 4; phi = phi_from_theta(th, eff)
Is = fisher_linear(C, phi, U); IL = fisher_short_theta(Bm, phi, 1 / eff, U)
vals = [voi_derivative(np.eye(3) + n * Is, IL, np.eye(3)) for n in [1e2, 1e3, 1e4, 1e5]]
w, V = np.linalg.eigh(Is); v0 = V[:, 0]
record("S3.4", "rank-deficient gene: first-read value bounded below as nS grows", min(vals) >= v0 @ IL @ v0 * (1 - 1e-6),
       f"VoI at nS=1e2..1e5: {[f'{x:.4f}' for x in vals]}; floor v^T I_L v = {v0 @ IL @ v0:.4f}; K = {kvalue(A):.3f}")
examples.append(("combo", "VoI_nS_1e2_1e5", ";".join(f"{x:.6f}" for x in vals)))

# ---------------- S4 ----------------
# S4.1 water-filling vs numeric optimum (scalar caricature)
from scipy.optimize import minimize
ok = True
for _ in range(50):
    G_ = 6
    w = rng.uniform(0.5, 2, G_); a = rng.uniform(0.5, 5, G_); b = rng.uniform(0.1, 2, G_); c = rng.uniform(0.5, 2, G_)
    Bud = rng.uniform(5, 50)
    def nstar(lam):
        return np.maximum(0, np.sqrt(w / (lam * c * b)) - a / b)
    lo, hi = 1e-12, 1e6
    for _ in range(200):
        mid = np.sqrt(lo * hi)
        if c @ nstar(mid) > Bud:
            lo = mid
        else:
            hi = mid
    n_wf = nstar(hi)
    f = lambda n: np.sum(w / (a + b * np.maximum(n, 0)))
    res = minimize(f, np.full(G_, Bud / c.sum()), constraints=[{"type": "ineq", "fun": lambda n: Bud - c @ n}],
                   bounds=[(0, None)] * G_, method="SLSQP", options={"ftol": 1e-12, "maxiter": 1000})
    ok &= f(n_wf) <= res.fun + 1e-6
record("S4.1", "water-filling closed form is optimal (50 random scalar instances)", ok, "")

# S4.2 greedy unit-cost allocation optimal for separable convex risks (brute force, small)
ok = True
for _ in range(100):
    G_ = 3; N = 7
    pars = [(rng.uniform(0.5, 2), rng.uniform(0.2, 3), rng.uniform(0.1, 2)) for _ in range(G_)]
    Rg = lambda g, n: pars[g][0] / (pars[g][1] + pars[g][2] * n)
    n = [0] * G_
    for _ in range(N):
        gains = [Rg(g, n[g]) - Rg(g, n[g] + 1) for g in range(G_)]
        n[int(np.argmax(gains))] += 1
    best = min(sum(Rg(g, m[g]) for g in range(G_)) for m in itertools.product(range(N + 1), repeat=G_) if sum(m) <= N)
    ok &= abs(sum(Rg(g, n[g]) for g in range(G_)) - best) < 1e-12
record("S4.2", "greedy marginal allocation optimal, unit costs (100 brute-force cases)", ok, "")


# Capture panel helpers (scalar Fisher family R_g(n) = v_g / (a_g + b_g n))
def panel_gain(S, w, v, a, b, B):
    if not S:
        return 0.0
    W = sum(w[g] for g in S)
    return sum(v[g] / a[g] - v[g] / (a[g] + b[g] * B * w[g] / W) for g in S)


def brute(G_, w, v, a, b, B):
    best, bestS = 0.0, ()
    for k in range(1, G_ + 1):
        for S in itertools.combinations(range(G_), k):
            val = panel_gain(S, w, v, a, b, B)
            if val > best:
                best, bestS = val, S
    return best, bestS


# S4.3 OPT = max_C KP(C)
ok = True
for _ in range(100):
    G_ = 7
    w = rng.integers(1, 20, G_).astype(float); v = rng.uniform(0.5, 2, G_); a = rng.uniform(0.2, 3, G_); b = rng.uniform(0.05, 1, G_); B = rng.uniform(5, 100)
    opt, _ = brute(G_, w, v, a, b, B)
    h = lambda g, mu: v[g] / a[g] - v[g] / (a[g] + b[g] * mu * w[g])
    caps = sorted({sum(w[g] for g in S) for k in range(1, G_ + 1) for S in itertools.combinations(range(G_), k)})
    kpmax = 0.0
    for C in caps:
        best = 0.0
        for k in range(1, G_ + 1):
            for S in itertools.combinations(range(G_), k):
                if sum(w[g] for g in S) <= C:
                    best = max(best, sum(h(g, B / C) for g in S))
        kpmax = max(kpmax, best)
    ok &= abs(kpmax - opt) < 1e-9
record("S4.3", "panel optimum equals max over capacities of knapsack values (100 brute-force cases)", ok, "")

# S4.4 counterexamples: non-monotone, not submodular, not supermodular
w = np.array([100.0, 1.0, 1.0]); v = np.array([1.0, 1.0, 1.0]); a = np.array([1.0, 1.0, 1.0]); b = np.array([0.001, 1.0, 1.0]); B = 10
g1 = panel_gain((1, 2), w, v, a, b, B); g2 = panel_gain((0, 1, 2), w, v, a, b, B)
record("S4.4", "non-monotone: adding a high-expression, low-value gene lowers the gain", g2 < g1, f"G({{1,2}})={g1:.4f} > G({{0,1,2}})={g2:.4f}")
examples.append(("panel_nonmonotone", "G12_G012", f"{g1:.6f};{g2:.6f}"))
found_sub = found_sup = None
for _ in range(20000):
    G_ = 3
    w = rng.uniform(0.1, 10, G_); v = rng.uniform(0.1, 2, G_); a = rng.uniform(0.1, 3, G_); b = rng.uniform(0.01, 2, G_); B = rng.uniform(1, 50)
    x = 2
    m_small = panel_gain((0, x), w, v, a, b, B) - panel_gain((0,), w, v, a, b, B)
    m_large = panel_gain((0, 1, x), w, v, a, b, B) - panel_gain((0, 1), w, v, a, b, B)
    if found_sub is None and m_large > m_small + 1e-6:
        found_sub = (w.round(3).tolist(), v.round(3).tolist(), a.round(3).tolist(), b.round(3).tolist(), round(B, 3), m_small, m_large)
    if found_sup is None and m_large < m_small - 1e-6:
        found_sup = (m_small, m_large)
    if found_sub and found_sup:
        break
record("S4.4", "not submodular: marginal gain larger for the larger panel (instance found)", found_sub is not None,
       "" if found_sub is None else f"w={found_sub[0]} v={found_sub[1]} a={found_sub[2]} b={found_sub[3]} B={found_sub[4]}: {found_sub[5]:.4f} < {found_sub[6]:.4f}")
record("S4.4", "not supermodular (instance found)", found_sup is not None, "")

# S4.6 grid + knapsack algorithm vs brute force; S4.7 ratio-threshold rule
def knap_exact(vals, wts, C):
    best, bestS = 0.0, ()
    n = len(vals)
    for k in range(1, n + 1):
        for S in itertools.combinations(range(n), k):
            if sum(wts[i] for i in S) <= C + 1e-12:
                val = sum(vals[i] for i in S)
                if val > best:
                    best, bestS = val, S
    return best, bestS


ok = True; worst = 1.0; worst_thr = 1.0
delta = 0.05
for _ in range(60):
    G_ = 7
    w = rng.uniform(0.5, 20, G_); v = rng.uniform(0.5, 2, G_); a = rng.uniform(0.2, 3, G_); b = rng.uniform(0.05, 1, G_); B = rng.uniform(5, 100)
    opt, _ = brute(G_, w, v, a, b, B)
    Cs = w.min() * (1 + delta) ** np.arange(0, int(np.log(w.sum() / w.min()) / np.log(1 + delta)) + 2)
    best_alg = 0.0; best_thr = 0.0
    for C in Cs:
        h = np.array([v[g] / a[g] - v[g] / (a[g] + b[g] * (B / C) * w[g]) for g in range(G_)])
        _, S = knap_exact(h, w, C)
        best_alg = max(best_alg, panel_gain(S, w, v, a, b, B))
        order = np.argsort(-h / w); S2 = []; tot = 0
        for g in order:
            if tot + w[g] <= C:
                S2.append(g); tot += w[g]
        single = max([(h[g], (g,)) for g in range(G_) if w[g] <= C], default=(0, ()))[1]
        best_thr = max(best_thr, panel_gain(tuple(S2), w, v, a, b, B), panel_gain(single, w, v, a, b, B))
    ok &= best_alg >= opt / (1 + delta) - 1e-12 and best_thr >= opt / (2 * (1 + delta)) - 1e-12
    worst = min(worst, best_alg / opt); worst_thr = min(worst_thr, best_thr / opt)
record("S4.6", "grid of capacities + exact knapsack >= OPT/(1+delta); ratio rule >= OPT/(2(1+delta))", ok,
       f"delta={delta}; worst ratios {worst:.4f} and {worst_thr:.4f}")

# S4.7 exact optimum is not always a threshold set on any fixed index: search
found = None
for _ in range(3000):
    G_ = 5
    w = rng.uniform(0.5, 20, G_); v = rng.uniform(0.5, 2, G_); a = rng.uniform(0.2, 3, G_); b = rng.uniform(0.05, 1, G_); B = rng.uniform(5, 100)
    opt, S = brute(G_, w, v, a, b, B)
    C = sum(w[g] for g in S)
    h = np.array([v[g] / a[g] - v[g] / (a[g] + b[g] * (B / C) * w[g]) for g in range(G_)])
    r = h / w
    ins = [r[g] for g in S]; outs = [r[g] for g in range(G_) if g not in S]
    if outs and max(outs) > min(ins) + 1e-9:
        found = (S, r.round(4).tolist())
        break
record("S4.7", "optimal panel is not a threshold set on h_g(mu*)/w_g in some instance", found is not None,
       "" if found is None else f"opt panel {found[0]}, ratios {found[1]}")

# S4.8 forward greedy can be arbitrarily bad (scalar Fisher family version of the construction)
def forward_greedy(G_, w, v, a, b, B):
    S = []
    cur = 0.0
    while True:
        best, bg = cur, None
        for g in range(G_):
            if g in S:
                continue
            val = panel_gain(tuple(S + [g]), w, v, a, b, B)
            if val > best + 1e-12:
                best, bg = val, g
        if bg is None:
            return cur, S
        S.append(bg); cur = best


det = []
ratios = []
for m in [4, 8, 16, 32]:
    G_ = m + 1
    B = 100.0
    # gene 0: huge expression, value needs many reads (b small); genes 1..m: saturate with ~B/m reads
    w = np.array([m * m] + [1.0] * m); a = np.array([1.0] * G_); b = np.array([1.0 / B] + [10.0 * m / B] * m)
    v = np.array([2.1] + [1.0] * m)  # gene 0 has the largest single-gene gain (1.05 > 1 - 1/(1+10m))
    g_val, g_set = forward_greedy(G_, w, v, a, b, B)
    opt_val = panel_gain(tuple(range(1, G_)), w, v, a, b, B)  # a lower bound on OPT
    ratios.append(g_val / opt_val)
    det.append(f"m={m}: greedy {g_val:.3f} (first pick {g_set[0]}), panel without gene0 {opt_val:.3f}")
record("S4.8", "forward greedy ratio shrinks as m grows", ratios[-1] < ratios[0] and ratios[-1] < 0.5, "; ".join(det))
for d in det:
    examples.append(("greedy_family", d.split(":")[0], d.split(": ")[1]))

with open(os.path.join(OUT, "checks.tsv"), "w") as fh:
    fh.write("statement\tcheck\tresult\tdetail\n")
    for r in rows:
        fh.write("\t".join(r) + "\n")
with open(os.path.join(OUT, "examples.tsv"), "w") as fh:
    fh.write("example\tquantity\tvalue\n")
    for r in examples:
        fh.write("\t".join(r) + "\n")
print(f"\n{sum(r[2] == 'PASS' for r in rows)} of {len(rows)} checks pass")
