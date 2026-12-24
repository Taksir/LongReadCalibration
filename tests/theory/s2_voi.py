"""S2: value of one more long read (tests written from the statement table in theory/statements.md).

Model: theory model (lib/tmodel.py): single-end short reads of length r=50 (A), 3'-anchored long reads (B),
J0 = Lam0 + n_S I_S^theta with Lam0 = I (tangent). W = I (squared error of usage) or the relative-error weight.
"""
from __future__ import annotations

import itertools

import numpy as np

from lib import fisher as F, scen
from lib.runner import Table
from lib.tmodel import TheoryGene

LAM0 = 1.0
NS_LIST = (10, 100, 1000, 10000)


def tg_list(kind, max_genes=None):
    return [TheoryGene(g) for g in scen.matrices(kind, "single_end")[:max_genes]]


def hmat(tg, theta):
    p = tg.B @ theta
    keep = p > 0
    return p[keep], (tg.B @ tg.Q)[keep] / p[keep, None]


def run_s21_s22(name="s2_1_2.tsv", max_genes=None):
    """S2.1 (formula vs direct inversion, bounds), S2.2 (monotone, convex, R', R'', limit), S2.3 (Jensen: exact n=1,2)."""
    cols = ["unit", "set", "gene", "T", "profile", "W", "nS", "n", "d1_direct", "d1_formula", "s21_rel_err", "s21_lo_ok",
            "s21_hi_ok", "s21_lo_slack", "r_mono", "r_convex", "rpp_formula", "rpp_fd", "rpp_rel_err", "strict_convex",
            "lim_rel_err", "s23_gap_n1", "s23_ok_n1", "s23_gap_n2", "s23_ok_n2"]
    tab = Table(name, cols)
    for kind in ("random", "real"):
        for gi, tg in enumerate(tg_list(kind, max_genes)):
            unit = f"{kind}:{tg.id}"
            if unit in tab.done:
                continue
            rng = np.random.default_rng(4000 + gi)
            rows = []
            for prof in scen.PROFILES:
                th = scen.theta_profile(tg.T, prof, rng)
                IS, IL = tg.IS(th), tg.IL(th)
                p, H = hmat(tg, th)
                d = tg.T - 1
                for Wk in ("identity", "relative"):
                    W = F.W_matrix(th, tg.Q, Wk)
                    for nS in NS_LIST:
                        J0 = LAM0 * np.eye(d) + nS * IS
                        for n in (0, 10, 1000):
                            J = J0 + n * IL
                            Ji = np.linalg.inv(J)
                            # S2.1
                            R0 = np.trace(W @ Ji)
                            d1 = 0.0
                            for c in range(len(p)):
                                d1 += p[c] * (R0 - np.trace(W @ np.linalg.inv(J + np.outer(H[c], H[c]))))
                            q = np.einsum("ci,ij,cj->c", H, Ji, H)
                            d1f = float(np.sum(p * np.einsum("ci,ij,jk,ck->c", H, Ji, W @ Ji, H) / (1 + q)))
                            Dl = float(np.trace(W @ Ji @ IL @ Ji))
                            lo = Dl / (1 + q.max())
                            r21 = abs(d1 - d1f) / abs(d1f)
                            # S2.2 on n -> R(n)
                            Rf = lambda m: F.risk(J0 + m * IL, W)
                            ns = np.array([0, 1, 2, 5, 10, 100, 1000, 10000.0])
                            Rv = np.array([Rf(m) for m in ns])
                            mono = int(np.all(np.diff(Rv) <= 1e-12 * Rv[:-1]))
                            conv = int(all((Rf(m + 1) - 2 * Rf(m) + Rf(max(m - 1, 0)) >= -1e-9 * Rf(m)) for m in (1, 2, 5, 50)))
                            rpp = 2 * float(np.trace(W @ Ji @ IL @ Ji @ IL @ Ji))
                            # R'' = -d Delta/dn : Richardson central difference of the (separately tested) Delta formula
                            h = 0.05 * min(max(n, 1.0), np.linalg.eigvalsh(J)[0] / max(np.linalg.eigvalsh(IL)[-1], 1e-300))
                            Dd = lambda hh: (tg_delta(J0, IL, W, n - hh) - tg_delta(J0, IL, W, n + hh)) / (2 * hh)
                            fd = (4 * Dd(h / 2) - Dd(h)) / 3
                            lim = np.nan
                            if Wk == "identity" and n == 1000 and nS == 10000:
                                lam = np.linalg.eigvalsh(IL)
                                if lam[0] > 1e-12 * lam[-1]:
                                    m = 1e9
                                    lim = abs(m ** 2 * tg_delta(J0, IL, W, m) - np.trace(W @ np.linalg.inv(IL))) / np.trace(W @ np.linalg.inv(IL))
                            # S2.3 exact enumeration n = 1, 2
                            e1 = sum(p[c] * np.trace(W @ np.linalg.inv(J0 + np.outer(H[c], H[c]))) for c in range(len(p)))
                            gap1 = e1 - F.risk(J0 + 1 * IL, W)
                            gap2 = np.nan
                            if len(p) <= 80 and n == 0:
                                e2 = 0.0
                                for a in range(len(p)):
                                    for b in range(len(p)):
                                        e2 += p[a] * p[b] * np.trace(W @ np.linalg.inv(J0 + np.outer(H[a], H[a]) + np.outer(H[b], H[b])))
                                gap2 = e2 - F.risk(J0 + 2 * IL, W)
                            sc = F.risk(J0 + IL, W)
                            rows.append(dict(set=kind, gene=tg.id, T=tg.T, profile=prof, W=Wk, nS=nS, n=n, d1_direct=d1,
                                             d1_formula=d1f, s21_rel_err=r21, s21_lo_ok=int(lo * (1 - 1e-9) <= d1f),
                                             s21_hi_ok=int(d1f <= Dl * (1 + 1e-9)), s21_lo_slack=d1f / lo, r_mono=mono,
                                             r_convex=conv, rpp_formula=rpp, rpp_fd=fd, rpp_rel_err=abs(rpp - fd) / abs(rpp),
                                             strict_convex=int(rpp > 0), lim_rel_err=lim, s23_gap_n1=gap1 / sc,
                                             s23_ok_n1=int(gap1 >= -1e-9 * sc), s23_gap_n2=gap2 / F.risk(J0 + 2 * IL, W) if n == 0 and not np.isnan(gap2) else np.nan,
                                             s23_ok_n2=int(gap2 >= -1e-9 * sc) if not np.isnan(gap2) else -1))
            tab.add(unit, rows)
    return tab.read()


def tg_delta(J0, IL, W, m):
    Ji = np.linalg.inv(J0 + m * IL)
    return float(np.trace(W @ Ji @ IL @ Ji))


def run_s23_mc(name="s2_3_mc.tsv", R=20000, max_genes=40):
    """S2.3 for larger n by Monte Carlo over class counts (S_n = H' diag(N) H)."""
    tab = Table(name, ["unit", "gene", "T", "profile", "nS", "n", "E_risk", "se", "R_n", "gap_over_se", "rel_gap"])
    for kind in ("random", "real"):
        for gi, tg in enumerate(tg_list(kind, max_genes)):
            unit = f"{kind}:{tg.id}"
            if unit in tab.done:
                continue
            rng = np.random.default_rng(5000 + gi)
            rows = []
            for prof in scen.PROFILES:
                th = scen.theta_profile(tg.T, prof, rng)
                IS = tg.IS(th)
                p, H = hmat(tg, th)
                d = tg.T - 1
                W = np.eye(d)
                for nS in (100, 10000):
                    J0 = LAM0 * np.eye(d) + nS * IS
                    for n in (5, 20, 100):
                        N = rng.multinomial(n, p / p.sum(), size=R)
                        S = np.einsum("rc,ci,cj->rij", N, H, H)
                        v = np.trace(np.linalg.inv(J0 + S), axis1=1, axis2=2)
                        e, se = v.mean(), v.std(ddof=1) / np.sqrt(R)
                        Rn = F.risk(J0 + n * tg.IL(th), W)
                        rows.append(dict(gene=tg.id, T=tg.T, profile=prof, nS=nS, n=n, E_risk=e, se=se, R_n=Rn,
                                         gap_over_se=(e - Rn) / se, rel_gap=(e - Rn) / Rn))
            tab.add(unit, rows)
    return tab.read()


def run_s27_s28(seed=77, n_search=200000):
    """S2.7: search for a counterexample (d=2). S2.8: discrete convexity of n -> E tr(W (J0+S_n)^-1), exact enumeration."""
    rng = np.random.default_rng(seed)
    out = {}
    # S2.7
    worst, found = 0.0, None
    inv = np.linalg.inv
    for _ in range(n_search):
        A_ = rng.standard_normal((2, 2))
        J = A_ @ A_.T + 0.05 * np.eye(2) * rng.random()
        h, k = rng.standard_normal(2) * np.exp(rng.standard_normal(2)), rng.standard_normal(2) * np.exp(rng.standard_normal(2))
        W = np.eye(2) if rng.random() < 0.5 else np.diag(rng.random(2) + 0.01)
        H, K = np.outer(h, h), np.outer(k, k)
        lhs = np.trace(W @ (inv(J) - inv(J + H)))
        rhs = np.trace(W @ (inv(J + K) - inv(J + K + H)))
        if lhs - rhs < worst:
            worst = lhs - rhs
            found = (J, h, k, W, lhs, rhs)
    out["s27_worst_lhs_minus_rhs"] = worst
    out["s27_example"] = found
    # S2.8: exact enumeration over class-count compositions for small random column-stochastic B
    viol = 0
    worst_second = np.inf
    cases = 0
    for trial in range(300):
        T = int(rng.integers(2, 5))
        C = int(rng.integers(T, 6))
        B = rng.dirichlet(np.ones(C) * rng.uniform(0.2, 2), size=T).T  # C x T, columns sum to 1
        theta = rng.dirichlet(np.ones(T))
        U = F.tangent_basis(T)
        p = B @ theta
        Hm = (B @ U) / p[:, None]
        d = T - 1
        J0 = np.diag(rng.uniform(0.01, 3, d)) * 10.0 ** rng.uniform(-2, 1)
        W = np.eye(d)
        f = []
        for n in range(0, 9):
            tot = 0.0
            for comp in compositions(n, C):
                prob = multinomial_pmf(comp, p)
                S = (Hm * np.array(comp)[:, None]).T @ Hm
                tot += prob * np.trace(W @ np.linalg.inv(J0 + S))
            f.append(tot)
        sec = np.diff(f, 2)
        cases += 1
        worst_second = min(worst_second, sec.min() / f[0])
        if np.any(sec < -1e-10 * f[0]):
            viol += 1
    out["s28_cases"], out["s28_violations"], out["s28_worst_rel_second_diff"] = cases, viol, worst_second
    return out


def compositions(n, k):
    if k == 1:
        yield (n,)
        return
    for i in range(n + 1):
        for rest in compositions(n - i, k - 1):
            yield (i,) + rest


def multinomial_pmf(comp, p):
    from math import lgamma, log, exp
    n = sum(comp)
    s = lgamma(n + 1)
    for c, pi in zip(comp, p):
        s += c * log(pi) - lgamma(c + 1) if pi > 0 else (0 if c == 0 else -np.inf)
    return exp(s)


if __name__ == "__main__":
    df = run_s21_s22()
    print(len(df))
    print("S2.1 rel err max", df.s21_rel_err.max(), " lo/hi ok", df.s21_lo_ok.min(), df.s21_hi_ok.min())
    print("S2.2 mono", df.r_mono.min(), "convex", df.r_convex.min(), "rpp err max", df.rpp_rel_err.max(), "strict", df.strict_convex.min(), "lim err max", df.lim_rel_err.max())
    print("S2.3 n=1 ok", df.s23_ok_n1.min(), "n=2 ok", df[df.s23_ok_n2 >= 0].s23_ok_n2.min())
    mc = run_s23_mc()
    print("S2.3 MC: gap/se min", mc.gap_over_se.min(), "rel gap min", mc.rel_gap.min())
    r = run_s27_s28()
    print(r)
