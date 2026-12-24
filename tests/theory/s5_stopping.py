"""S5 (stopping rule) and the revised S2.8, tested from the statement table in theory/statements.md.

Own code. The only values taken from the theory's files are the numbers we try to reproduce
(compared at the end), and the S2.8 counterexample inputs (B, theta, J0) which are re-evaluated here.
F(n) = R(n) + lam*c*n. Fisher-form risk R(n) = tr(W (J0 + n I_L)^-1), Delta = -R'.
"""
from __future__ import annotations

import itertools
from functools import lru_cache
from math import factorial, lgamma

import numpy as np
from scipy.optimize import brentq

from lib import fisher as F, scen
from lib.tmodel import TheoryGene


# ------------------------------------------------------------------ Fisher-form helpers (matrix)
def rnd_pd(rng, d, spread=2.0):
    Qm, _ = np.linalg.qr(rng.standard_normal((d, d)))
    ev = 10 ** rng.uniform(-spread, spread, d)
    return (Qm * ev) @ Qm.T


def rnd_psd(rng, d, rank=None):
    rank = rank or int(rng.integers(1, d + 1))
    M = rng.standard_normal((d, rank)) * 10 ** rng.uniform(-1, 1)
    return M @ M.T


class Fm:
    """Fisher-form risk of one gene."""

    def __init__(self, J0, IL, W):
        self.J0, self.IL, self.W = J0, IL, W

    def R(self, n):
        return float(np.trace(self.W @ np.linalg.inv(self.J0 + n * self.IL)))

    def D(self, n):
        Ji = np.linalg.inv(self.J0 + n * self.IL)
        return float(np.trace(self.W @ Ji @ self.IL @ Ji))

    def Rpp(self, n):
        Ji = np.linalg.inv(self.J0 + n * self.IL)
        return 2 * float(np.trace(self.W @ Ji @ self.IL @ Ji @ self.IL @ Ji))

    def nstar(self, lc):
        """Oracle stopping point: Delta(n*) = lc, or 0."""
        if self.D(0.0) <= lc:
            return 0.0
        hi = 1.0
        while self.D(hi) > lc:
            hi *= 2
            if hi > 1e18:
                return np.inf
        return brentq(lambda x: self.D(x) - lc, 0.0, hi, xtol=1e-12 * hi, rtol=1e-13)


def rnd_fm(rng, d=None):
    d = d or int(rng.integers(1, 6))
    W = np.eye(d) if rng.random() < 0.5 else rnd_pd(rng, d, 1.0)
    return Fm(rnd_pd(rng, d), rnd_psd(rng, d), W)


# ------------------------------------------------------------------ S5.1
def run_s51(n=3000, seed=51):
    rng = np.random.default_rng(seed)
    w_conc, w_a, w_b, w_eq = 0, 0, 0, 0
    worst = [0.0, 0.0, 0.0]
    for _ in range(n):
        m = rnd_fm(rng)
        for nn in (0.0, 10 ** rng.uniform(-2, 4)):
            R, Dn, Rpp = m.R(nn), m.D(nn), m.Rpp(nn)
            slack = (R * Rpp - 2 * Dn ** 2) / (R * Rpp)
            worst[0] = min(worst[0], slack)
            w_conc += int(slack < -1e-9)
        n2 = 10 ** rng.uniform(-2, 4)
        lhs = m.R(0) ** 2 / (m.R(0) + n2 * m.D(0))
        worst[1] = min(worst[1], (m.R(n2) - lhs) / m.R(n2))
        w_a += int(m.R(n2) < lhs * (1 - 1e-9))
        n1, n2 = np.sort(10 ** rng.uniform(-2, 4, 2))
        if m.D(n2) > 0:
            gap = 1 / m.D(n2) - 1 / m.D(n1) - 2 * (n2 - n1) / m.R(n1)
            worst[2] = min(worst[2], gap / (1 / m.D(n2)))
            w_b += int(gap < -1e-9 / m.D(n2))
    # scalar family: which parts are equalities?
    eq_conc, eq_a, eq_b_int, eq_b_diff = 0.0, 0.0, 0.0, 0.0
    for _ in range(300):
        v, a, b = rng.uniform(0.2, 3), 10 ** rng.uniform(-2, 1), 10 ** rng.uniform(-3, 1)
        m = Fm(np.array([[a]]), np.array([[b]]), np.array([[v]]))
        n1, n2 = np.sort(10 ** rng.uniform(-2, 4, 2))
        eq_conc = max(eq_conc, abs(m.R(n1) * m.Rpp(n1) - 2 * m.D(n1) ** 2) / (m.R(n1) * m.Rpp(n1)))
        eq_a = max(eq_a, abs(m.R(n2) - m.R(0) ** 2 / (m.R(0) + n2 * m.D(0))) / m.R(n2))
        eq_b_int = max(eq_b_int, abs(1 / m.D(n2) - 1 / m.D(n1) - 2 * (n2 - n1) / m.R(n1)) / (1 / m.D(n2)))
        h_ = 1e-4 * n1
        dd = ((1 / m.D(n1 + h_)) - (1 / m.D(n1 - h_))) / (2 * h_)
        eq_b_diff = max(eq_b_diff, abs(dd - 2 / m.R(n1)) / (2 / m.R(n1)))
    w_eq = dict(concavity=eq_conc, a=eq_a, b_integrated=eq_b_int, b_differential=eq_b_diff,
                example_v1_a1_b1=(1 / sc_D(1.0, 1, 1, 1) - 1 / sc_D(0.0, 1, 1, 1), 2 * 1.0 / sc_R(0.0, 1, 1, 1)))
    # real genes (theory model, theta coordinates, J0 = I + n_S I_S)
    viol_real, n_real = 0, 0
    rng2 = np.random.default_rng(52)
    for kind in ("random", "real"):
        for g in scen.matrices(kind, "single_end")[::3]:
            tg = TheoryGene(g)
            th = scen.theta_profile(tg.T, "skewed", rng2)
            IS, IL = tg.IS(th), tg.IL(th)
            for nS in (100, 10000):
                m = Fm(np.eye(tg.T - 1) + nS * IS, IL, np.eye(tg.T - 1))
                nn = 10 ** rng2.uniform(0, 4)
                viol_real += int(m.R(nn) * m.Rpp(nn) < 2 * m.D(nn) ** 2 * (1 - 1e-8))
                n_real += 1
    return dict(n=n, concavity_viol=w_conc, a_viol=w_a, b_viol=w_b, worst_rel_slack=worst, scalar_equality_worst=w_eq,
                real_viol=viol_real, real_n=n_real)


# ------------------------------------------------------------------ S5.2
def run_s52(n=300, seed=53):
    rng = np.random.default_rng(seed)
    bad_arg, bad_budget, bad_mono, bad_batch, bad_scalar, bad_multi = 0, 0, 0, 0, 0, 0
    worst_F = 0.0
    for _ in range(n):
        m = rnd_fm(rng)
        lc = m.D(0.0) * 10 ** rng.uniform(-4, 0.3)
        ns = m.nstar(lc)
        Fn = lambda x: m.R(x) + lc * x
        grid = np.unique(np.concatenate([[0.0], np.geomspace(1e-3, max(ns * 5, 10) if np.isfinite(ns) else 1e6, 4000)]))
        Fg = np.array([Fn(x) for x in grid])
        worst_F = max(worst_F, (Fn(ns) - Fg.min()) / abs(Fn(0.0)))
        bad_arg += int(Fn(ns) > Fg.min() * (1 + 1e-9) + 1e-12)
        bad_budget += int(lc * ns > m.R(0) - m.R(ns) + 1e-9 * m.R(0))
        ns2 = m.nstar(lc * 2)
        bad_mono += int(ns2 > ns + 1e-9 * max(ns, 1))
        mm = max(ns / 7.0, 1e-3)
        ks = np.arange(0, 60)
        Rk = np.array([m.R(k * mm) for k in ks])
        Fk = Rk + lc * ks * mm
        stop = np.where((Rk[:-1] - Rk[1:]) < lc * mm)[0]
        k_rule = int(stop[0]) if len(stop) else len(ks) - 1
        bad_batch += int(Fk[k_rule] > Fk.min() * (1 + 1e-9) + 1e-12)
    for _ in range(300):
        v, a, b = rng.uniform(0.2, 3), 10 ** rng.uniform(-2, 1), 10 ** rng.uniform(-3, 1)
        m = Fm(np.array([[a]]), np.array([[b]]), np.array([[v]]))
        lc = m.D(0) * 10 ** rng.uniform(-3, 0.3)
        cf = max(0.0, (np.sqrt(v * b / lc) - a) / b)
        bad_scalar += int(abs(cf - m.nstar(lc)) > 1e-6 * max(cf, 1.0))
    # several genes, free allocation == S4.1 water-filling for the budget sum c_g n_g*
    import s4_alloc as s4
    for _ in range(100):
        G = int(rng.integers(2, 12))
        v, a, b, w, c = s4.rand_instance(rng, G)
        lam = np.max(s4.Dl(0, v, a, b) / c) * 10 ** rng.uniform(-3, -0.01)
        ng = np.maximum(0, (np.sqrt(v * b / (lam * c)) - a) / b)
        Bud = float((c * ng).sum())
        nw, _ = s4.waterfill(v, a, b, c, Bud)
        bad_multi += int(np.abs(nw - ng).max() > 1e-6 * max(1.0, ng.max()))
    return dict(n=n, argmin_viol=bad_arg, budget_viol=bad_budget, mono_viol=bad_mono, batch_viol=bad_batch,
                scalar_viol=bad_scalar, multi_viol=bad_multi, worst_F_excess=worst_F)


# ------------------------------------------------------------------ S5.3
def sc_R(n, v, a, b):
    return v / (a + b * n)


def sc_D(n, v, a, b):
    return v * b / (a + b * n) ** 2


def run_s53(n=300, seed=54):
    rng = np.random.default_rng(seed)
    res = dict(a_viol=0, b_ineq_viol=0, b_equal_viol=0, b_strict_ok=0, b_flag_viol=0, c_formula_viol=0, c_equal_viol=0,
               d_viol=0, e_viol=0, n=n)
    for _ in range(n):
        G = int(rng.integers(2, 8))
        v = rng.uniform(0.3, 3, G); a = 10 ** rng.uniform(-2, 0.5, G); b = 10 ** rng.uniform(-3, 0, G); w = 10 ** rng.uniform(-1, 1, G)
        lc = np.max(sc_D(0, v, a, b)) * 10 ** rng.uniform(-3, -0.3)
        Wt = w.sum()
        FS = lambda N: sum(sc_R(N * w / Wt, v, a, b)) + lc * N
        DS = lambda N: float(np.sum(w / Wt * sc_D(N * w / Wt, v, a, b)))
        # (a) stop condition vs grid minimisation
        Ns = brentq(lambda N: DS(N) - lc, 0, 1e12) if DS(0) > lc else 0.0
        grid = np.geomspace(1e-3, max(Ns, 1) * 4, 6000)
        res["a_viol"] += int(FS(Ns) > min(FS(x) for x in grid) * (1 + 1e-9) + 1e-12)
        # (b) F_S(N*) >= sum F_g(n_g*), genes
        ng = np.maximum(0, (np.sqrt(v * b / (lc)) - a) / b)
        Fg = sum(sc_R(ng, v, a, b)) + lc * ng.sum()
        res["b_ineq_viol"] += int(FS(Ns) < Fg * (1 - 1e-9))
        if np.all(ng > 0):
            # agreement iff n_g*/w_g constant: take weights proportional to n_g*
            w2 = ng.copy()
            W2 = w2.sum()
            F2 = lambda N: sum(sc_R(N * w2 / W2, v, a, b)) + lc * N
            N2 = brentq(lambda N: float(np.sum(w2 / W2 * sc_D(N * w2 / W2, v, a, b))) - lc, 0, 1e12)
            res["b_equal_viol"] += int(abs(F2(N2) - Fg) > 1e-8 * Fg or abs(N2 - ng.sum()) > 1e-6 * ng.sum())
            # unequal: strict inequality and under/over sequencing flags
            if Ns > 0:
                ngs = Ns * w / Wt
                D_at = sc_D(ngs, v, a, b)
                res["b_strict_ok"] += int(FS(Ns) > Fg * (1 + 1e-12))
                res["b_flag_viol"] += int(not (np.any(D_at > lc * (1 + 1e-9)) and np.any(D_at < lc * (1 - 1e-9))) and np.ptp(ng / w) > 1e-6 * np.mean(ng / w))
        # (c) price of capture, a = 0
        u = v / b
        FS0 = lambda N: sum(sc_R(N * w / Wt, v, 0.0, b)) + lc * N
        FS0min = min(FS0(x) for x in np.geomspace(1e-3, 1e12, 20000))
        f_ref = sum(2 * np.sqrt(u * lc) for _ in [0])  # not used
        free = sum(2 * np.sqrt(v / b * lc) for _ in [0])
        # exact minima: free = sum_g 2 sqrt(u_g lc), fixed = 2 sqrt(lc W sum u/w)
        ratio_closed = np.sqrt(Wt * np.sum(u / w)) / np.sum(np.sqrt(u))
        free_num = sum(min(sc_R(x, v[g], 0.0, b[g]) + lc * x for x in np.geomspace(1e-6, 1e12, 20000)) for g in range(G))
        ratio_num = FS0min / free_num
        res["c_formula_viol"] += int(abs(ratio_num - ratio_closed) > 2e-3 * ratio_closed)
        w3 = np.sqrt(u)
        res["c_equal_viol"] += int(abs(np.sqrt(w3.sum() * np.sum(u / w3)) / np.sum(np.sqrt(u)) - 1) > 1e-12)
        # (d) nested panels
        ng_pos = np.maximum(0, (np.sqrt(v * b / lc) - a) / b)
        act = np.where(ng_pos > 0)[0]
        if len(act):
            tau = ng_pos[act] / w[act]
            vs = np.unique(np.round(tau, 15))
            got = np.zeros(G)
            tot, prev = 0.0, 0.0
            for vj in np.sort(tau):
                S = act[tau >= vj - 1e-15]
                mj = (vj - prev) * w[S].sum()
                got[S] += mj * w[S] / w[S].sum()
                tot += mj
                prev = vj
            res["d_viol"] += int(np.abs(got - ng_pos).max() > 1e-8 * max(1, ng_pos.max()) or abs(tot - ng_pos.sum()) > 1e-8 * ng_pos.sum())
        # (e) best next-batch panel under incremental gains
        if G <= 7:
            n0 = rng.uniform(0, 5, G)
            N = 10 ** rng.uniform(-1, 2)
            def gain(S):
                S = list(S); Wl = w[S].sum()
                return sum(sc_R(n0[S], v[S], a[S], b[S])) - sum(sc_R(n0[S] + N * w[S] / Wl, v[S], a[S], b[S]))
            best = max(gain(S) for k in range(1, G + 1) for S in itertools.combinations(range(G), k))
            def KP(C):
                bb = 0.0
                for k in range(1, G + 1):
                    for S in itertools.combinations(range(G), k):
                        S = list(S)
                        if w[S].sum() <= C * (1 + 1e-12):
                            bb = max(bb, float(np.sum(sc_R(n0[S], v[S], a[S], b[S]) - sc_R(n0[S] + (N / C) * w[S], v[S], a[S], b[S]))))
                return bb
            Cs = sorted({w[list(S)].sum() for k in range(1, G + 1) for S in itertools.combinations(range(G), k)})
            kp = max(KP(C) for C in Cs)
            res["e_viol"] += int(abs(best - kp) > 1e-9 * max(best, 1e-12))
    # the two published price-of-capture figures: 10 equal genes, weights geometric from 1 to s
    pr = {}
    for s in (1, 10, 100):
        w = np.geomspace(1, s, 10); u = np.ones(10)
        pr[s] = float(np.sqrt(w.sum() * np.sum(u / w)) / np.sum(np.sqrt(u)))
    res["price_of_capture"] = pr
    return res


# ------------------------------------------------------------------ S5.4
def run_s54a(seed=55):
    rng = np.random.default_rng(seed)
    viol, n = 0, 0
    worst = np.inf
    for kind in ("random", "real"):
        for g in scen.matrices(kind, "default")[::4]:
            M = g["A_L"]
            T = g["T"]
            Q = F.tangent_basis(T)
            for _ in range(3):
                x = rng.dirichlet(np.ones(T) * 2)
                xh = np.clip(x * np.exp(rng.normal(0, 0.3, T)), 1e-6, None); xh /= xh.sum()
                p, ph = M @ x, M @ xh
                keep = p > 0
                r = p[keep] / ph[keep]
                I = F.fisher_one_read(M, x, Q)
                Ih = F.fisher_one_read(M, xh, Q)
                lo = np.linalg.eigvalsh(Ih - r.min() * I).min() / np.linalg.eigvalsh(I).max()
                hi = np.linalg.eigvalsh(r.max() * I - Ih).min() / np.linalg.eigvalsh(I).max()
                ratio = ph[keep] / p[keep]
                ok_ratio = (ratio.min() >= (xh / x).min() * (1 - 1e-9)) and (ratio.max() <= (xh / x).max() * (1 + 1e-9))
                viol += int(lo < -1e-9 or hi < -1e-9 or not ok_ratio)
                worst = min(worst, lo, hi)
                n += 1
    return dict(n=n, violations=viol, worst_eig_slack=worst)


def perturb_fm(rng, m, eps):
    """Plug-in instance with Loewner factors: J0^ in [1/(1+eps), 1/(1-eps)] J0 and the same for I_L."""
    def pert(M, psd):
        d = M.shape[0]
        w, V = np.linalg.eigh(M)
        Sq = (V * np.sqrt(np.maximum(w, 0))) @ V.T
        Qm, _ = np.linalg.qr(rng.standard_normal((d, d)))
        ev = rng.uniform(1 / (1 + eps), 1 / (1 - eps), d)
        return Sq @ (Qm * ev) @ Qm.T @ Sq
    return Fm(pert(m.J0, False), pert(m.IL, True), m.W)


def regret_on_grid(m, mh, lc, grid):
    Fm_ = np.array([m.R(x) + lc * x for x in grid])
    Fh = np.array([mh.R(x) + lc * x for x in grid])
    i_star, i_hat = int(Fm_.argmin()), int(Fh.argmin())
    Rt = np.array([m.R(x) for x in grid]); Rh = np.array([mh.R(x) for x in grid])
    a_ = min(1.0, (Rh / Rt).min()); b_ = max(1.0, (Rh / Rt).max())
    return Fm_[i_hat] - Fm_[i_star], a_, b_, Rt[i_hat], Rt[i_star], Fm_[i_star]


def run_s54bd(n=400, seed=56):
    rng = np.random.default_rng(seed)
    vb, vd_F, vd_R, n_d = 0, 0, 0, 0
    worst_b, worst_dF, worst_dR = -np.inf, -np.inf, -np.inf
    for _ in range(n):
        m = rnd_fm(rng)
        lc = m.D(0.0) * 10 ** rng.uniform(-4, -0.2)
        ns = m.nstar(lc)
        grid = np.unique(np.concatenate([[0.0], np.geomspace(1e-2, max(ns * 6, 100), 600), [ns]]))
        eps = rng.uniform(0.02, 0.6)
        mh = perturb_fm(rng, m, eps)
        reg, a_, b_, Rhat, Rstar, Fstar = regret_on_grid(m, mh, lc, grid)
        bound = (1 - a_) * Rhat + (b_ - 1) * Rstar
        worst_b = max(worst_b, (reg - bound) / max(Fstar, 1e-300))
        vb += int(reg > bound * (1 + 1e-9) + 1e-12 * Fstar)
        # (d): Loewner factors give a = 1-eps, b = 1+eps for R; relative regret <= 2 eps/(1-eps)
        lim = 2 * eps / (1 - eps)
        worst_dF = max(worst_dF, reg / Fstar - lim); worst_dR = max(worst_dR, reg / max(Rstar, 1e-300) - lim)
        vd_F += int(reg / Fstar > lim * (1 + 1e-9)); vd_R += int(reg / max(Rstar, 1e-300) > lim * (1 + 1e-9)); n_d += 1
    return dict(n=n, b_viol=vb, worst_b_excess_over_F=worst_b, d_viol_base_F=vd_F, d_viol_base_Rstar=vd_R, n_d=n_d,
                worst_d_base_F=worst_dF, worst_d_base_R=worst_dR)


def run_s54c(reps=150, seed=57, m_batch=50, K=40, nS=2000):
    """Sequential batch rule with plug-in estimates (genes of the check model, theta = fragment fractions)."""
    from lib import mc
    from lib.quantities import GeneQ
    rng = np.random.default_rng(seed)
    gl = [g for g in scen.matrices("random", "default") if 3 <= g["T"] <= 4][:6]
    viol, tot, worst = 0, 0, -np.inf
    for g in gl:
        th = scen.theta_profile(g["T"], "skewed", rng)
        qt = GeneQ(g, th, lam0=1.0)
        mt = Fm(qt.J(nS, 0), qt.IL, qt.W)
        lc = mt.D(0.0) * 10 ** -2.5
        grid = np.arange(0, K + 1) * m_batch
        Rt = np.array([mt.R(x) for x in grid])
        stop_o = np.where((Rt[:-1] - Rt[1:]) < lc * m_batch)[0]
        k_o = int(stop_o[0]) if len(stop_o) else K
        Ft = Rt + lc * grid
        for _ in range(reps):
            cS = rng.multinomial(nS, g["A_S"] @ th)[None, :]
            seq = rng.choice(g["A_L"].shape[0], size=K * m_batch, p=(g["A_L"] @ th))
            Ths = []
            for k in range(K + 1):
                cL = np.bincount(seq[: k * m_batch], minlength=g["A_L"].shape[0])[None, :]
                est, _ = mc.em_batch(g["A_S"], g["A_L"], cS, cL, alpha=np.full(g["T"], 1.5), iters=400, tol=1e-8)
                Ths.append(est[0])
            def mh_of(thh):
                qh = GeneQ(g, thh, lam0=1.0)
                return Fm(qh.J(nS, 0), qh.IL, qt.W)
            k_hat = K
            for k in range(K):
                mh = mh_of(Ths[k])
                if mh.R(k * m_batch) - mh.R((k + 1) * m_batch) < lc * m_batch:
                    k_hat = k
                    break
            use = k_hat if k_hat <= k_o else max(k_hat - 1, 0)
            mh = mh_of(Ths[use])
            Rh = np.array([mh.R(x) for x in grid])
            a_ = min(1.0, (Rh / Rt).min()); b_ = max(1.0, (Rh / Rt).max())
            reg = Ft[k_hat] - Ft[k_o]
            bound = (1 - a_) * Rt[k_hat] + (b_ - 1) * Rt[k_o]
            viol += int(reg > bound * (1 + 1e-9) + 1e-12)
            worst = max(worst, (reg - bound) / Ft[k_o])
            tot += 1
    return dict(n=tot, violations=viol, worst_excess_over_F=worst)


def run_s54e(seed=58, reps=2000, delta=0.1):
    """Coverage of |p^_c/p_c - 1| <= eps with eps = sqrt(3 log(4 C K/delta)/(n p_min)), K = 1 batch, one read type each."""
    rng = np.random.default_rng(seed)
    out = []
    for kind in ("random",):
        for g in scen.matrices(kind, "default")[:12]:
            T = g["T"]
            th = np.ones(T) / T
            for name, M in (("S", g["A_S"]), ("L", g["A_L"])):
                p = M @ th
                keep = p > 0
                pm = p[keep].min()
                C = int(keep.sum())
                eps_target = 0.5
                n = int(np.ceil(3 * np.log(4 * C * 1 / delta) / (eps_target ** 2 * pm)))
                eps = np.sqrt(3 * np.log(4 * C * 1 / delta) / (n * pm))
                if eps > 1 or n > 5e8:
                    continue
                counts = rng.multinomial(n, p / p.sum(), size=reps)
                ph = counts / n
                dev = np.abs(ph[:, keep] / p[keep] - 1).max(1)
                out.append(dict(gene=g["id"], read=name, C=C, n=n, eps=eps, miss=float((dev > eps).mean()), max_dev=float(dev.max())))
    return out


# ------------------------------------------------------------------ S5.5, S5.6
def run_s55(n=600, seed=59):
    rng = np.random.default_rng(seed)
    v1, v2, vs, worst = 0, 0, 0, -np.inf
    n_ok = 0
    for _ in range(n):
        m = rnd_fm(rng)
        mh = perturb_fm(rng, m, rng.uniform(0.02, 0.7))
        lc = mh.D(0.0) * 10 ** rng.uniform(-3, -0.05)
        if mh.D(0.0) <= lc:
            continue
        nh = mh.nstar(lc)
        ns = m.nstar(lc)
        if not np.isfinite(nh) or not np.isfinite(ns):
            continue
        reg = (m.R(nh) + lc * nh) - (m.R(ns) + lc * ns)
        e = abs(lc - m.D(nh))
        Rmin = m.R(min(nh, ns))
        b1 = Rmin * e ** 2 / (2 * lc * m.D(nh))
        eta = max(mh.D(nh) / m.D(nh), m.D(nh) / mh.D(nh)) - 1
        b2 = eta ** 2 / 2 * Rmin
        v1 += int(reg > b1 * (1 + 1e-7) + 1e-12 * Rmin)
        v2 += int(reg > b2 * (1 + 1e-7) + 1e-12 * Rmin)
        worst = max(worst, (reg - b1) / max(Rmin, 1e-300))
        n_ok += 1
    for _ in range(2000):
        v, a, b = rng.uniform(0.2, 3), 10 ** rng.uniform(-2, 1), 10 ** rng.uniform(-3, 1)
        eps = rng.uniform(0.01, 0.5)
        rm, rp = 1 - eps, 1 + eps
        ah, bh = a * rng.uniform(rm, rp), b * rng.uniform(rm, rp)
        nn = 10 ** rng.uniform(-2, 5)
        ratio = sc_D(nn, v, ah, bh) / sc_D(nn, v, a, b)
        vs += int(not (rm / rp ** 2 * (1 - 1e-9) <= ratio <= rp / rm ** 2 * (1 + 1e-9)))
    return dict(n=n_ok, b1_viol=v1, b2_viol=v2, scalar_interval_viol=vs, worst_rel=worst)


def delta1(J, A, theta, Q, W):
    p = A @ theta
    keep = p > 0
    Hc = (A @ Q)[keep] / p[keep, None]
    Ji = np.linalg.inv(J)
    q = np.einsum("ci,ij,cj->c", Hc, Ji, Hc)
    return float(np.sum(p[keep] * np.einsum("ci,ij,jk,ck->c", Hc, Ji, W @ Ji, Hc) / (1 + q))), q.max(), Hc, p[keep]


def run_s56(seed=60, n_genes=60):
    rng = np.random.default_rng(seed)
    viol_order, viol_reg, viol_Bi, n = 0, 0, 0, 0
    worst = -np.inf
    for kind in ("random", "real"):
        for g in scen.matrices(kind, "single_end")[::5][:n_genes]:
            tg = TheoryGene(g)
            th = scen.theta_profile(tg.T, "skewed", rng)
            Q = tg.Q
            IS, IL = tg.IS(th), tg.IL(th)
            for nS in (100, 3000):
                J0 = np.eye(tg.T - 1) + nS * IS
                W = np.eye(tg.T - 1)
                m = Fm(J0, IL, W)
                lc = m.D(0.0) * 10 ** rng.uniform(-3.5, -1.0)
                ns = m.nstar(lc)
                grid = np.concatenate([[0.0], np.geomspace(1e-2, max(ns * 3, 10), 3000)])
                d1 = np.array([delta1(J0 + x * IL, tg.B, th, Q, W)[0] for x in grid])
                idx = np.where(d1 <= lc)[0]
                if not len(idx):
                    continue
                if idx[0] == 0:
                    n1 = 0.0
                else:
                    dfun = lambda x: delta1(J0 + x * IL, tg.B, th, Q, W)[0] - lc
                    n1 = brentq(dfun, grid[idx[0] - 1], grid[idx[0]], xtol=1e-12 * grid[idx[0]], rtol=1e-13)
                q = delta1(J0 + n1 * IL, tg.B, th, Q, W)[1]
                Fn = lambda x: m.R(x) + lc * x
                reg = Fn(n1) - Fn(ns)
                bound = q ** 2 / 2 * m.R(n1)
                viol_order += int(n1 > ns * (1 + 1e-9) + 1e-9)
                viol_reg += int(reg > bound * (1 + 1e-6) + 1e-12 * Fn(ns))
                worst = max(worst, (reg - bound) / Fn(ns))
                n += 1
    # B = I: q_t = (sd_t / theta_t)^2
    worst_q = 0.0
    for _ in range(200):
        T = int(rng.integers(2, 6)); th = rng.dirichlet(np.ones(T) * 2)
        Q = F.tangent_basis(T)
        B = np.eye(T)
        J = rnd_pd(rng, T - 1, 1.0)
        _, q, Hc, p = delta1(J, B, th, Q, np.eye(T - 1))
        sd = np.sqrt(np.diag(Q @ np.linalg.inv(J) @ Q.T))
        worst_q = max(worst_q, abs(q - ((sd / th) ** 2).max()) / q)
    return dict(n=n, order_viol=viol_order, regret_viol=viol_reg, worst_excess_over_F=worst, B_identity_q_err=worst_q)


# ------------------------------------------------------------------ S5.7 (exact DP, Dirichlet, full-length reads, W = I)
def rho(alpha):
    a0 = sum(alpha)
    return sum(a * (a0 - a) for a in alpha) / (a0 ** 2 * (a0 + 1))


def dp_costs(alpha0, lc, H):
    """Exact optimal cost, one-step-rule cost and best fixed n for m = 1 read per batch, horizon H."""
    T = len(alpha0)
    a0 = tuple(float(x) for x in alpha0)

    @lru_cache(maxsize=None)
    def opt(state, k):
        a = sum(state)
        r = rho(state)
        if k == H:
            return r
        cont = lc + sum(state[i] / a * opt(state[:i] + (state[i] + 1,) + state[i + 1:], k + 1) for i in range(T))
        return min(r, cont)

    def one_step_stop(state):
        a = sum(state)
        er = sum(state[i] / a * rho(state[:i] + (state[i] + 1,) + state[i + 1:]) for i in range(T))
        return rho(state) - er < lc

    @lru_cache(maxsize=None)
    def one(state, k):
        a = sum(state)
        r = rho(state)
        if k == H or one_step_stop(state):
            return r
        return lc + sum(state[i] / a * one(state[:i] + (state[i] + 1,) + state[i + 1:], k + 1) for i in range(T))

    # best fixed n: E rho after n reads = rho0 a0/(a0+n) (S2.5b closed form is tested separately; here use DP-free recursion)
    @lru_cache(maxsize=None)
    def exp_rho(state, k, n):
        if k == n:
            return rho(state)
        a = sum(state)
        return sum(state[i] / a * exp_rho(state[:i] + (state[i] + 1,) + state[i + 1:], k + 1, n) for i in range(T))
    fixed = min(exp_rho(a0, 0, n) + lc * n for n in range(0, H + 1)) if T == 2 and H <= 300 else None
    if T > 2:
        al = sum(a0)
        fixed = min(rho(a0) * al / (al + n) + lc * n for n in range(0, H + 1))
    # closed stop set check (A_k subset A_{k+1}) along reachable states
    closed = True
    seen = {(a0, 0)}
    frontier = [(a0, 0)]
    while frontier and closed:
        nf = []
        for st, k in frontier:
            if k == H:
                continue
            stops = one_step_stop(st)
            for i in range(T):
                nxt = st[:i] + (st[i] + 1,) + st[i + 1:]
                if stops and not one_step_stop(nxt) and k + 1 < H:
                    closed = False
                if (nxt, k + 1) not in seen:
                    seen.add((nxt, k + 1)); nf.append((nxt, k + 1))
        frontier = nf
    return opt(a0, 0), one(a0, 0), fixed, closed


REF_57 = [((1, 1), 1e-3, 120, (0.0338067, 0.0338067, 0.0345185)),
          ((10, 1), 1e-3, 120, (0.013488, 0.013488, 0.0136263)),
          ((10, 1), 1e-4, 300, (0.00633469, 0.00633634, 0.006685)),
          ((1, 1), 1e-4, 300, (0.0110096, 0.0110102, 0.0113471)),
          ((3, 2, 4), 1e-3, 60, (0.0390322, 0.0390322, 0.0390741)),
          ((20, 1, 1), 1e-4, 80, (0.00571923, 0.00571966, 0.00585138)),
          ((1, 1, 1), 1e-4, 80, (0.0137137, 0.0137138, 0.0138423))]


def run_s57():
    out = []
    for al, lc, H, ref in REF_57:
        o, s, f, closed = dp_costs(al, lc, H)
        out.append(dict(alpha=al, lc=lc, H=H, opt=o, one=s, fixed=f, closed=closed, ref=ref,
                        max_rel_dev_vs_ref=max(abs(o - ref[0]) / ref[0], abs(s - ref[1]) / ref[1], abs(f - ref[2]) / ref[2])))
    # S5.7a: exact one-step expectation for Dirichlet-multinomial draws
    worst_a = 0.0
    for al in ([10, 1], [3, 2, 4], [1, 1, 1], [20, 1, 1]):
        a0 = sum(al)
        for m in (1, 2, 3):
            tot = 0.0
            for comp in itertools.product(range(m + 1), repeat=len(al)):
                if sum(comp) != m:
                    continue
                lp = lgamma(m + 1) - sum(lgamma(c + 1) for c in comp) + lgamma(a0) - lgamma(a0 + m) + sum(lgamma(al[i] + comp[i]) - lgamma(al[i]) for i in range(len(al)))
                tot += np.exp(lp) * rho([al[i] + comp[i] for i in range(len(al))])
            worst_a = max(worst_a, abs(tot - rho(al) * a0 / (a0 + m)) / rho(al))
    # S5.7c Dirichlet numbers
    v10_1 = rho((10, 1)) / (11 + 1)
    v10_2 = rho((10, 2)) / (12 + 1)
    # S5.7d / e: scan for strict DP gains and the largest relative loss of the one-step rule
    best = (0.0, None)
    cases = 0
    strict = 0
    for al in ((1, 1), (2, 1), (5, 1), (10, 1), (20, 1), (3, 3), (1, 1, 1), (4, 1, 1)):
        for lc in (1e-2, 1e-3, 3e-4, 1e-4):
            H = 120 if len(al) == 2 else 40
            o, s, f, cl = dp_costs(al, lc, H)
            cases += 1
            if s > o * (1 + 1e-9):
                strict += 1
            if (s - o) / o > best[0]:
                best = ((s - o) / o, (al, lc, H))
    # S5.7b: when the stop set is closed, one step is optimal (checked on the scan)
    closed_cases, closed_bad = 0, 0
    for al in ((1, 1), (2, 1), (5, 1), (10, 1), (3, 3), (1, 1, 1)):
        for lc in (1e-2, 3e-3, 1e-3, 1e-4):
            H = 100 if len(al) == 2 else 30
            o, s, f, cl = dp_costs(al, lc, H)
            if cl:
                closed_cases += 1
                closed_bad += int(abs(s - o) > 1e-12 * o)
    return dict(table=out, worst_a=worst_a, v10_1=v10_1, v10_2=v10_2, scan_cases=cases, scan_strict=strict, scan_max_loss=best,
                closed_cases=closed_cases, closed_bad=closed_bad)


def run_s57c_working(seed=61, n=4000):
    """Gaussian working model: does the exact one-read value Delta_1(J) rise after an observed read? random search."""
    rng = np.random.default_rng(seed)
    rises = 0
    ex = None
    for _ in range(n):
        T = int(rng.integers(3, 6)); C = int(rng.integers(T, T + 4))
        B = rng.dirichlet(np.ones(C) * 0.5, size=T).T
        th = rng.dirichlet(np.ones(T) * 2)
        Q = F.tangent_basis(T)
        J = rnd_pd(rng, T - 1, 1.0)
        IL = F.fisher_one_read(B, th, Q)
        W = np.eye(T - 1)
        d0 = delta1(J, B, th, Q, W)[0]
        p = B @ th
        Hc = (B @ Q) / p[:, None]
        best = max(delta1(J + np.outer(Hc[c], Hc[c]), B, th, Q, W)[0] for c in range(C) if p[c] > 0)
        if best > d0 * (1 + 1e-9):
            rises += 1
            ex = ex or (d0, best, T, C)
    return dict(n=n, rises=rises, example=ex)


# ------------------------------------------------------------------ S5.8
def run_s58(n=300, seed=62):
    rng = np.random.default_rng(seed)
    bad_opt, bad_thr, bad_mono = 0, 0, 0
    for _ in range(n):
        G = int(rng.integers(2, 10))
        pi = rng.dirichlet(np.ones(G)); vv = rng.uniform(0.1, 3, G); tt = rng.uniform(0.1, 3, G); tau0 = rng.uniform(0.2, 3)
        best, bs = 0.0, ()
        for k in range(0, G + 1):
            for S in itertools.combinations(range(G), k):
                S = list(S)
                r = (pi[S] * vv[S]).sum() / (tau0 + (pi[S] * tt[S]).sum())
                if r > best + 1e-15:
                    best, bs = r, tuple(S)
        psi = lambda r: float(np.sum(pi * np.maximum(vv - r * tt, 0)) - r * tau0)
        rstar = brentq(psi, 0, 1e6)
        bad_opt += int(abs(rstar - best) > 1e-9 * max(best, 1e-12))
        acc = set(np.where(vv / tt > rstar * (1 + 1e-12))[0]); rej = set(np.where(vv / tt < rstar * (1 - 1e-12))[0])
        S = set(bs)
        bad_thr += int(not (acc <= S and not (S & rej)))
        g = int(rng.integers(G)); vv2 = vv.copy(); vv2[g] += rng.uniform(0, 2)
        psi2 = lambda r: float(np.sum(pi * np.maximum(vv2 - r * tt, 0)) - r * tau0)
        bad_mono += int(brentq(psi2, 0, 1e6) < rstar - 1e-9)
    return dict(n=n, opt_viol=bad_opt, threshold_viol=bad_thr, monotone_viol=bad_mono)


# ------------------------------------------------------------------ S2.8 (revised)
def compositions(n, k):
    if k == 1:
        yield (n,)
        return
    for i in range(n + 1):
        for r in compositions(n - i, k - 1):
            yield (i,) + r


def exp_risk_series(B, theta, J0, nmax=2, W=None):
    T = B.shape[1]
    Q = F.tangent_basis(T)
    p = B @ theta
    keep = p > 0
    Hm = (B @ Q)[keep] / p[keep, None]
    pk = p[keep]
    W = np.eye(T - 1) if W is None else W
    f = []
    for n in range(nmax + 1):
        tot = 0.0
        for comp in compositions(n, len(pk)):
            lp = lgamma(n + 1) - sum(lgamma(c + 1) for c in comp) + sum(c * np.log(pi) for c, pi in zip(comp, pk))
            S = (Hm * np.array(comp)[:, None]).T @ Hm
            tot += np.exp(lp) * np.trace(W @ np.linalg.inv(J0 + S))
        f.append(tot)
    return f


def s28_given_counterexample():
    # full-precision inputs as listed in results/theory_checks/stopping_examples.tsv (round 3; round 2 used the 6-decimal rounded copy)
    B = np.array([[0.05924767473499421, 0.37720434096870487, 0.5561511419181193, 0.001524670171592895],
                  [0.47083236002874324, 0.12735896611446923, 0.0, 0.9984753298284071],
                  [0.4699199652362626, 0.49543669291682596, 0.4438488580818807, 0.0]])
    th = np.array([0.44367093886601294, 0.2858837340740866, 0.03155102365882385, 0.23889430340107667])
    J0 = np.array([[1.0507834424510971, -0.6169353309925534, 0.17570054094915863],
                   [-0.6169353309925534, 0.3835825509731378, -0.1195172275421701],
                   [0.17570054094915863, -0.1195172275421701, 0.07613209367619306]])
    # tangent basis: left singular vectors of the centring matrix (so that J0, given in that basis, is read correctly)
    u, s, _ = np.linalg.svd(np.eye(4) - np.ones((4, 4)) / 4)
    U = u[:, :3]
    p = B @ th
    Hm = (B @ U) / p[:, None]
    f = []
    for n in range(3):
        tot = 0.0
        for comp in compositions(n, 3):
            lp = lgamma(n + 1) - sum(lgamma(c + 1) for c in comp) + sum(c * np.log(pi) for c, pi in zip(comp, p))
            S = (Hm * np.array(comp)[:, None]).T @ Hm
            tot += np.exp(lp) * np.trace(np.linalg.inv(J0 + S))
        f.append(tot)
    ev = np.linalg.eigvalsh(J0)
    return dict(f=f, second_diff=f[2] - 2 * f[1] + f[0], eig=ev.tolist(), cond=float(ev[-1] / ev[0]), C=3, T=4)


def run_s28_search(n_per=6000, seed=28):
    """Why the first S2.8 run found nothing: rates by family of random instances, exact enumeration n <= 2, W = I."""
    rng = np.random.default_rng(seed)
    out = {}
    fams = ["first_run: diag J0, dense B, C>=T", "full J0, dense B, C>=T", "full J0, dense B, C<T", "full J0 ill-conditioned, sparse B, C<T",
            "diag J0 ill-conditioned, sparse B, C<T", "B = I (open case), full J0 ill-conditioned"]
    for fam in fams:
        viol, tot, worst = 0, 0, 0.0
        feats = []
        for _ in range(n_per):
            T = int(rng.integers(2, 5))
            if "C<T" in fam:
                T = int(rng.integers(3, 5))
                C = int(rng.integers(2, T))
            elif fam.startswith("B = I"):
                C = T
            else:
                C = int(rng.integers(T, 6))
            if fam.startswith("B = I"):
                Bm = np.eye(T)
            else:
                Bm = rng.dirichlet(np.ones(C) * (0.2 if "sparse" in fam else rng.uniform(0.5, 2)), size=T).T
                if "sparse" in fam:
                    Bm = np.where(Bm < 0.02, 0.0, Bm)
                    Bm = Bm / Bm.sum(0, keepdims=True)
            th = rng.dirichlet(np.ones(T))
            d = T - 1
            if fam.startswith("first_run") or fam.startswith("diag"):
                base = np.diag(rng.uniform(0.01, 3, d)) * 10.0 ** rng.uniform(-2, 1)
                J0 = base if fam.startswith("first_run") else np.diag(10 ** rng.uniform(-2, 0.5, d))
            elif "ill" in fam:
                J0 = rnd_pd(rng, d, 1.0) * 10 ** rng.uniform(-1, 0.5)
                w_, V_ = np.linalg.eigh(J0); w_ = np.clip(w_, 1e-2, None); J0 = (V_ * w_) @ V_.T
            else:
                J0 = rnd_pd(rng, d, 1.0) * 10 ** rng.uniform(-1, 0.5)
            f = exp_risk_series(Bm, th, J0, nmax=2)
            sec = f[2] - 2 * f[1] + f[0]
            tot += 1
            if sec < -1e-10 * f[0]:
                viol += 1
                worst = min(worst, float(sec / f[0]))
        out[fam] = dict(violations=viol, n=tot, worst_rel=worst)
    return out


if __name__ == "__main__":
    for name, fn in [("S5.1", run_s51), ("S5.2", run_s52), ("S5.3", run_s53), ("S5.4a", run_s54a), ("S5.4b,d", run_s54bd), ("S5.5", run_s55),
                     ("S5.6", run_s56), ("S5.8", run_s58), ("S2.8 given", s28_given_counterexample), ("S2.8 search", run_s28_search)]:
        print(name, fn())
    print("S5.4e", run_s54e())
    print("S5.4c", run_s54c())
    r = run_s57()
    for row in r["table"]:
        print(row)
    print({k: v for k, v in r.items() if k != "table"})
    print("S5.7c working", run_s57c_working())
