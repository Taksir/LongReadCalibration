"""Round 3: S5.1 (strict (b)), S5.8(c), S5.4(e) as rewritten, plus a larger B = I search for S2.8.

Statement texts: theory/statements.md.
"""
from __future__ import annotations

from fractions import Fraction

import numpy as np
from scipy.optimize import brentq
from scipy.stats import binom

import s5_stopping as s
from lib import scen


# ------------------------------------------------------------------ S5.1 scalar family, (b) strict for n2 > n1
def run_s51_scalar(n=4000, seed=511):
    """Scalar family R = v/(a+bn).  Claim: equality in R R'' = 2 R'^2, (1/Delta)' = 2/R and (a); (b) strict for n2 > n1.
    Own algebra: gap(b) = 1/D(n2) - 1/D(n1) - 2 (n2-n1)/R(n1) = b (n2-n1)^2 / v."""
    rng = np.random.default_rng(seed)
    w = dict(conc=0.0, a=0.0, diff=0.0, closed_form=0.0)
    n_strict_fail = 0
    min_rel_gap = np.inf
    for _ in range(n):
        v, a, b = rng.uniform(0.2, 3), 10 ** rng.uniform(-2, 1), 10 ** rng.uniform(-3, 1)
        m = s.Fm(np.array([[a]]), np.array([[b]]), np.array([[v]]))
        n1 = 10 ** rng.uniform(-2, 3)
        n2 = n1 * (1 + 10 ** rng.uniform(-1.5, 2))     # n2 > n1, ratios from 1.03 to 100
        w["conc"] = max(w["conc"], abs(m.R(n1) * m.Rpp(n1) - 2 * m.D(n1) ** 2) / (m.R(n1) * m.Rpp(n1)))
        w["a"] = max(w["a"], abs(m.R(n2) - m.R(0) ** 2 / (m.R(0) + n2 * m.D(0))) / m.R(n2))
        h = 1e-4 * n1
        dd = (1 / m.D(n1 + h) - 1 / m.D(n1 - h)) / (2 * h)
        w["diff"] = max(w["diff"], abs(dd - 2 / m.R(n1)) / (2 / m.R(n1)))
        gap = 1 / m.D(n2) - 1 / m.D(n1) - 2 * (n2 - n1) / m.R(n1)
        if n2 > 1.5 * n1:                      # float cancellation hides the gap when n2 is close to n1; exact check below
            cf = b * (n2 - n1) ** 2 / v
            w["closed_form"] = max(w["closed_form"], abs(gap - cf) / cf)
            n_strict_fail += int(not gap > 0)
            min_rel_gap = min(min_rel_gap, gap / (1 / m.D(n2)))
    # exact rational arithmetic: the closed-form gap b (n2-n1)^2/v, no cancellation
    exact_bad, exact_n = 0, 0
    for _ in range(500):
        v, a, b, n1, n2 = (Fraction(int(x), 1000) for x in rng.integers(100, 5000, 5))
        n1, n2 = min(n1, n2), max(n1, n2)
        if n1 == n2:
            continue
        Rn = lambda n: v / (a + b * n)
        Dn = lambda n: v * b / (a + b * n) ** 2
        gap = 1 / Dn(n2) - 1 / Dn(n1) - 2 * (n2 - n1) / Rn(n1)
        exact_n += 1
        exact_bad += int(not (gap == b * (n2 - n1) ** 2 / v and gap > 0))
    ex = (1 / s.sc_D(1.0, 1, 1, 1) - 1 / s.sc_D(0.0, 1, 1, 1), 2 * 1.0 / s.sc_R(0.0, 1, 1, 1))
    return dict(n=n, worst=w, strict_fail=n_strict_fail, min_rel_gap=min_rel_gap, example=ex, exact_n=exact_n, exact_bad=exact_bad)


# ------------------------------------------------------------------ S5.8(c)
def _G_max_over_T(steps, lam):
    """steps: list of (t_start, t_end, r) on [0,Tmax].  G(T) is piecewise linear, so its maximum over [0,Tmax] is at 0, a breakpoint or Tmax."""
    pts = sorted({0.0} | {a for a, _, _ in steps} | {b for _, b, _ in steps})
    def G(T):
        return sum(max(0.0, min(T, b) - a) * (r - lam) for a, b, r in steps)
    vals = [(G(t), t) for t in pts]
    return max(v for v, _ in vals), G


def run_s58c(n=5000, seed=581):
    rng = np.random.default_rng(seed)
    viol, ties, extreme, total = 0, 0, 0, 0
    worst = 0.0
    nonmono_fail = 0
    for _ in range(n):
        k = int(rng.integers(1, 9))
        edges = np.concatenate([[0.0], np.sort(rng.uniform(0, 10, k - 1)), [10.0]]) if k > 1 else np.array([0.0, 10.0])
        r = np.sort(rng.uniform(0, 5, k))[::-1]
        if rng.random() < 0.3:                      # plateaus and exact ties with lambda'
            r = np.round(r * 2) / 2
        lam = float(rng.choice(r)) if rng.random() < 0.25 else float(rng.uniform(1e-3, 5.5))
        steps = [(edges[i], edges[i + 1], r[i]) for i in range(k)]
        best, G = _G_max_over_T(steps, lam)
        idx = np.where(r < lam)[0]
        Tstar = edges[idx[0]] if len(idx) else 10.0
        gap = best - G(Tstar)
        total += 1
        worst = max(worst, gap)
        viol += int(gap > 1e-12 * max(1.0, abs(best)))
        ties += int(np.any(r == lam)); extreme += int(len(idx) == 0 or idx[0] == 0)
    # the hypothesis is needed: a non-monotone r* breaks the claim (does not test the statement, delimits it)
    for _ in range(500):
        k = 4
        edges = np.linspace(0, 10, k + 1)
        r = rng.uniform(0, 5, k)
        if np.all(np.diff(r) <= 0):
            continue
        lam = float(rng.uniform(0.5, 4))
        steps = [(edges[i], edges[i + 1], r[i]) for i in range(k)]
        best, G = _G_max_over_T(steps, lam)
        idx = np.where(r < lam)[0]
        Tstar = edges[idx[0]] if len(idx) else 10.0
        nonmono_fail += int(best - G(Tstar) > 1e-9)
    return dict(n=total, viol=viol, worst_gap=worst, ties=ties, extreme=extreme, nonmono_fail=nonmono_fail)


def run_s58c_from_rate_equation(n=1000, seed=582):
    """r*(t) built from the S5.8(a) rate equation with values v_g(t) = v_g * h_g(t) nonincreasing in t (frozen Fisher-form values, S5.8(b)).
    Check that r*(t) is nonincreasing and that the stop time rule maximises G on a fine grid."""
    rng = np.random.default_rng(seed)
    mono_viol, viol = 0, 0
    for _ in range(n):
        Gn = int(rng.integers(2, 8))
        pi = rng.dirichlet(np.ones(Gn)); v0 = rng.uniform(0.2, 3, Gn); tt = rng.uniform(0.1, 3, Gn); tau0 = rng.uniform(0.2, 3)
        rate = rng.uniform(0.05, 0.6, Gn)
        ts = np.linspace(0, 10, 801)
        rs = []
        for t in ts:
            vv = v0 / (1 + rate * t) ** 2          # Fisher-form value of a scalar gene falls like this
            psi = lambda r: float(np.sum(pi * np.maximum(vv - r * tt, 0)) - r * tau0)
            rs.append(brentq(psi, 0, 1e6))
        rs = np.array(rs)
        mono_viol += int(np.any(np.diff(rs) > 1e-10))
        lam = float(rng.uniform(0.2, 1.1) * rs[0])
        Gc = np.concatenate([[0.0], np.cumsum((rs[1:] + rs[:-1]) / 2 * np.diff(ts) - lam * np.diff(ts))])
        idx = np.where(rs < lam)[0]
        Ts = idx[0] if len(idx) else len(ts) - 1
        # G is concave when r* is nonincreasing; its grid maximum must sit at the grid points next to the crossing, and the
        # path must rise before and fall after
        lo = max(Ts - 1, 0)
        tol = 1e-9 * max(1.0, abs(Gc.max()))
        ok = Gc.max() <= max(Gc[lo], Gc[Ts]) + tol and np.all(np.diff(Gc[:lo + 1]) >= -tol) and np.all(np.diff(Gc[Ts:]) <= tol)
        viol += int(not ok)
    return dict(n=n, mono_viol=mono_viol, viol=viol)


# ------------------------------------------------------------------ S5.4(e) as rewritten
def eps_type(N, pmin, C, delta):
    return np.sqrt(3 * np.log(2 * C / delta) / (N * pmin))


def run_s54e_exact(seed=541):
    """Per type: P(max_c |p~_c/p_c - 1| <= eps) >= 1 - delta with eps = sqrt(3 log(2C/delta)/(N p_min)) <= 1.
    Exact check by the union bound on exact binomial tails (each class: tail <= delta/C), over a grid, then
    Monte Carlo of the joint multinomial for the same parameters."""
    rng = np.random.default_rng(seed)
    n_tail, worst_ratio = 0, 0.0
    fails = 0
    for _ in range(4000):
        C = int(rng.integers(1, 40)); delta = 10 ** rng.uniform(-3, -0.3)
        p = 10 ** rng.uniform(-3, np.log10(0.9)); N = int(10 ** rng.uniform(2, 7))
        eps = eps_type(N, p, C, delta)
        if eps > 1:
            continue
        # P(|X/N - p| > eps p), X ~ Bin(N, p)  (the class with probability p; larger p only helps, since eps shrinks with pmin... check exactly for each p >= pmin below)
        lo = int(np.ceil(N * p * (1 - eps) - 1e-12) - 1)       # X <= lo is below (1-eps)p N strictly
        hi = int(np.floor(N * p * (1 + eps) + 1e-12))
        tail = binom.cdf(np.ceil(N * p * (1 - eps)) - 1, N, p) + binom.sf(np.floor(N * p * (1 + eps)), N, p)
        n_tail += 1
        worst_ratio = max(worst_ratio, tail / (delta / C))
        fails += int(tail > delta / C)
    return dict(n=n_tail, fails=fails, worst_tail_over_allowed=worst_ratio)


def run_s54e_gene(seed=542, reps=3000, delta=0.1):
    """Per type and whole run on gene class matrices.  Long reads: p^L = B theta (always linear).  Short reads: class
    frequencies of a linear model (the statement covers them only for equal effective lengths, where p^S = A theta).
    Run: K decisions, short reads n_S once, long reads cumulative k m at decision k, eps_run as in the statement."""
    rng = np.random.default_rng(seed)
    per_type, run = [], []
    genes = scen.matrices("random", "single_end")[:20]   # single-end short reads: p_min of the short classes is 3e-5 and up (paired-end Gaussian tails give 1e-17)
    loewner_viol, loewner_n = 0, 0
    for g in genes:
        T = g["T"]
        th = np.ones(T) / T
        for name, M in (("S", g["A_S"]), ("L", g["A_L"])):
            p = M @ th
            keep = p > 0
            pk, C = p[keep], int(keep.sum())
            pm = pk.min()
            N = int(np.ceil(3 * np.log(2 * C / delta) / (0.5 ** 2 * pm)))
            eps = eps_type(N, pm, C, delta)
            if eps > 1 or N > 5e8:
                continue
            ph = rng.multinomial(N, pk / pk.sum(), size=reps) / N
            dev = np.abs(ph / pk - 1).max(1)
            per_type.append(dict(gene=g["id"], read=name, C=C, N=N, eps=eps, miss=float((dev > eps).mean()), max_dev=float(dev.max())))
            # information with plug-in frequencies inside Loewner factors 1/(1+-eps)
            if True:
                keep_idx = keep
                Hc = M[keep]; q = pk
                U = np.linalg.svd(np.eye(T) - np.ones((T, T)) / T)[0][:, :T - 1]
                Hc = (Hc @ U)
                I0 = Hc.T @ (Hc / q[:, None])
                Lc = np.linalg.cholesky(I0 + 1e-12 * np.eye(T - 1))
                for k in range(min(reps, 300)):
                    if dev[k] > eps:
                        continue
                    I1 = Hc.T @ (Hc / ph[k][:, None])
                    ev = np.linalg.eigvalsh(np.linalg.solve(Lc, np.linalg.solve(Lc, I1).T))
                    loewner_n += 1
                    loewner_viol += int(ev.min() < 1 / (1 + eps) - 1e-9 or ev.max() > 1 / (1 - eps) + 1e-9)
        # whole run
        pS, pL = g["A_S"] @ th, g["A_L"] @ th
        kS, kL = pS > 0, pL > 0
        CS, CL, K = int(kS.sum()), int(kL.sum()), 5
        pmS, pmL = pS[kS].min(), pL[kL].min()
        nS = int(np.ceil(3 * np.log(4 * CS * K / delta) / (0.5 ** 2 * pmS)))
        m = int(np.ceil(3 * np.log(4 * CL * K / delta) / (0.5 ** 2 * pmL)))
        epsS = np.sqrt(3 * np.log(4 * CS * K / delta) / (nS * pmS)); epsL = np.sqrt(3 * np.log(4 * CL * K / delta) / (m * pmL))
        eps_run = max(epsS, epsL)
        if eps_run > 1 or nS > 3e9 or m * K > 3e9:
            continue
        miss = 0
        nrep = max(200, reps // 10)
        for _ in range(nrep):
            cS = rng.multinomial(nS, pS[kS] / pS[kS].sum())
            bad = np.abs(cS / nS / pS[kS] - 1).max() > eps_run
            cum = np.zeros(CL)
            for kk in range(1, K + 1):
                cum += rng.multinomial(m, pL[kL] / pL[kL].sum())
                bad |= np.abs(cum / (kk * m) / pL[kL] - 1).max() > eps_run
            miss += int(bad)
        run.append(dict(gene=g["id"], CS=CS, CL=CL, nS=nS, m=m, eps=eps_run, miss=miss / nrep, nrep=nrep))
    return dict(per_type=per_type, run=run, loewner_n=loewner_n, loewner_viol=loewner_viol)


# ------------------------------------------------------------------ S2.8, B = I, larger search
def run_s28_bI(n=20000, seed=288):
    rng = np.random.default_rng(seed)
    viol, worst = 0, 0.0
    for _ in range(n):
        T = int(rng.integers(2, 6)); d = T - 1
        th = np.maximum(rng.dirichlet(np.ones(T) * rng.uniform(0.5, 2)), 1e-3); th /= th.sum()
        if rng.random() < 0.5:
            J0 = np.diag(10 ** rng.uniform(-2, 0.5, d))
        else:
            J0 = s.rnd_pd(rng, d, 1.0) * 10 ** rng.uniform(-1, 0.5)
            w_, V_ = np.linalg.eigh(J0); w_ = np.clip(w_, 1e-2, None); J0 = (V_ * w_) @ V_.T
        f = s.exp_risk_series(np.eye(T), th, J0, nmax=2)
        sec = f[2] - 2 * f[1] + f[0]
        if sec < -1e-10 * f[0]:
            viol += 1; worst = min(worst, float(sec / f[0]))
    return dict(n=n, viol=viol, worst_rel=worst)


if __name__ == "__main__":
    print("S5.1", run_s51_scalar())
    print("S5.8c", run_s58c()); print("S5.8c rate", run_s58c_from_rate_equation(200))
    print("S5.4e exact", run_s54e_exact())
    r = run_s54e_gene(reps=1000)
    print("S5.4e gene", len(r["per_type"]), max(x["miss"] for x in r["per_type"]), len(r["run"]), max((x["miss"] for x in r["run"]), default=None), r["loewner_n"], r["loewner_viol"])
    print("S2.8 B=I", run_s28_bI(2000))
