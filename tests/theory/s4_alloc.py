"""S4: allocation statements, scalar Fisher family R_g(n) = v_g / (a_g + b_g n) and (S4.1, S4.2) matrix risks."""
from __future__ import annotations

import itertools

import numpy as np
from scipy.optimize import linprog, minimize

from lib import fisher as F, scen
from lib.quantities import GeneQ


# ---------------------------------------------------------------- scalar family helpers
def R(n, v, a, b):
    return v / (a + b * n)


def Dl(n, v, a, b):
    return v * b / (a + b * n) ** 2


def h(mu, w, v, a, b):
    return v / a - v / (a + b * mu * w)


def Gset(S, B, w, v, a, b):
    S = list(S)
    if not S:
        return 0.0
    W = w[S].sum()
    return float(np.sum(h(B / W, w[S], v[S], a[S], b[S])))


def rand_instance(rng, G):
    v = rng.uniform(0.2, 3, G)
    a = 10 ** rng.uniform(-2, 1, G)
    b = 10 ** rng.uniform(-3, 1, G)
    w = 10 ** rng.uniform(-1, 1.5, G)
    c = rng.uniform(0.5, 3, G)
    return v, a, b, w, c


# ---------------------------------------------------------------- S4.1
def waterfill(v, a, b, c, B):
    """Closed form n_g = max(0, sqrt(v/(lam c b)) - a/b); lam by bisection on the budget (independent of any solver)."""
    f = lambda lam: np.sum(c * np.maximum(0, np.sqrt(v / (lam * c * b)) - a / b)) - B
    lo, hi = 1e-18, np.max(v * b / (a ** 2 * c)) * 1.0000001
    for _ in range(300):
        mid = np.sqrt(lo * hi)
        if f(mid) > 0:
            lo = mid
        else:
            hi = mid
    lam = np.sqrt(lo * hi)
    return np.maximum(0, np.sqrt(v / (lam * c * b)) - a / b), lam


def run_s41(n_inst=300, seed=1):
    rng = np.random.default_rng(seed)
    worst_obj, worst_kkt, worst_budget = 0.0, 0.0, 0.0
    for _ in range(n_inst):
        G = int(rng.integers(2, 25))
        v, a, b, w, c = rand_instance(rng, G)
        B = 10 ** rng.uniform(0, 4)
        n, lam = waterfill(v, a, b, c, B)
        obj = np.sum(R(n, v, a, b))
        worst_budget = max(worst_budget, abs((c * n).sum() - B) / B)
        # numerical solver on scaled variables
        x0 = np.full(G, B / c.sum())
        res = minimize(lambda x: np.sum(R(x, v, a, b)) / np.sum(R(0, v, a, b)), x0, jac=lambda x: -Dl(x, v, a, b) / np.sum(R(0, v, a, b)),
                       bounds=[(0, None)] * G, constraints=[{"type": "eq", "fun": lambda x: (c * x).sum() - B, "jac": lambda x: c}],
                       method="SLSQP", options=dict(maxiter=2000, ftol=1e-14))
        obj_s = res.fun * np.sum(R(0, v, a, b))
        worst_obj = max(worst_obj, (obj - obj_s) / obj_s)  # closed form must not be worse than the solver
        act = n > 1e-12
        kkt = max(np.abs(Dl(n[act], v[act], a[act], b[act]) / c[act] - lam).max() / lam if act.any() else 0,
                  max(0, (Dl(0, v[~act], a[~act], b[~act]) / c[~act] / lam - 1).max()) if (~act).any() else 0)
        worst_kkt = max(worst_kkt, kkt)
    return dict(worst_obj_rel_excess_over_solver=worst_obj, worst_kkt=worst_kkt, worst_budget=worst_budget, n=n_inst)


def run_s41_matrix(seed=3, n_trials=30):
    """S4.1 with true matrix risks: dual (KKT) solver by nested bisection vs a generic constrained solver.
    The KKT point must have an objective no larger than the generic solver's (convex problem)."""
    rng = np.random.default_rng(seed)
    gl = scen.matrices("real", "default")
    worst_excess = -np.inf
    for trial in range(n_trials):
        idx = rng.choice(len(gl), size=int(rng.integers(3, 8)), replace=False)
        qs = []
        for i in idx:
            g = gl[i]
            th = scen.theta_profile(g["T"], "skewed", rng)
            qs.append((GeneQ(g, th, lam0=1.0), 10 ** rng.uniform(1, 4)))
        k = len(qs)
        c = rng.uniform(0.5, 2, k)
        B = 10 ** rng.uniform(1, 4)

        def n_of(lam):
            out = np.zeros(k)
            for g_, ((q, nS), cg) in enumerate(zip(qs, c)):
                if q.delta(nS, 0.0) <= lam * cg:
                    continue
                lo, hi = 0.0, 1.0
                while q.delta(nS, hi) > lam * cg:
                    hi *= 2
                for _ in range(80):
                    mid = 0.5 * (lo + hi)
                    if q.delta(nS, mid) > lam * cg:
                        lo = mid
                    else:
                        hi = mid
                out[g_] = 0.5 * (lo + hi)
            return out
        lo, hi = 1e-30, max(q.delta(nS, 0.0) / cg for (q, nS), cg in zip(qs, c))
        for _ in range(120):
            mid = np.sqrt(lo * hi)
            if (c * n_of(mid)).sum() > B:
                lo = mid
            else:
                hi = mid
        n_kkt = n_of(np.sqrt(lo * hi))
        Rf = lambda x: sum(q.R(nS, xi) for (q, nS), xi in zip(qs, x))
        R0 = Rf(np.zeros(k))
        res = minimize(lambda x: Rf(x) / R0, np.full(k, B / c.sum()), jac=lambda x: -np.array([q.delta(nS, xi) for (q, nS), xi in zip(qs, x)]) / R0,
                       bounds=[(0, None)] * k, constraints=[{"type": "eq", "fun": lambda x: (c * x).sum() - B, "jac": lambda x: c}],
                       method="SLSQP", options=dict(maxiter=3000, ftol=1e-15))
        worst_excess = max(worst_excess, (Rf(n_kkt) - Rf(res.x)) / Rf(res.x))
    return dict(worst_rel_excess_of_kkt_over_solver=worst_excess, n=n_trials)


# ---------------------------------------------------------------- S4.2
def run_s42(n_inst=400, seed=2):
    rng = np.random.default_rng(seed)
    viol_greedy, viol_round, worst_round = 0, 0, -np.inf
    for _ in range(n_inst):
        G = int(rng.integers(2, 5))
        v, a, b, w, c = rand_instance(rng, G)
        Bint = int(rng.integers(1, 10))
        best = np.inf
        for comp in comps(Bint, G):
            best = min(best, np.sum(R(np.array(comp, float), v, a, b)))
        n = np.zeros(G)
        for _ in range(Bint):
            gains = Dl(n, v, a, b)  # marginal decrement of one more read, exact differences below
            gains = R(n, v, a, b) - R(n + 1, v, a, b)
            n[np.argmax(gains)] += 1
        if np.sum(R(n, v, a, b)) > best * (1 + 1e-12):
            viol_greedy += 1
        # S4.2b rounding bound, unit costs, continuous optimum
        cc = np.ones(G)
        ns, _ = waterfill(v, a, b, cc, float(Bint))
        fl = np.floor(ns)
        loss = np.sum(R(fl, v, a, b)) - np.sum(R(ns, v, a, b))
        bound = np.sum(Dl(fl, v, a, b))
        worst_round = max(worst_round, (loss - bound) / max(bound, 1e-300))
        viol_round += int(loss > bound * (1 + 1e-9))
    return dict(greedy_violations=viol_greedy, rounding_violations=viol_round, worst_rel_excess=worst_round, n=n_inst)


def comps(n, k):
    if k == 1:
        yield (n,)
        return
    for i in range(n + 1):
        for r in comps(n - i, k - 1):
            yield (i,) + r


# ---------------------------------------------------------------- S4.3, S4.4, S4.6, S4.7, S4.8
def subsets(G):
    for k in range(1, G + 1):
        for S in itertools.combinations(range(G), k):
            yield S


def KP_bruteforce(C, B, w, v, a, b):
    best, bS = 0.0, ()
    G = len(w)
    for S in subsets(G):
        if w[list(S)].sum() <= C * (1 + 1e-12):
            val = float(np.sum(h(B / C, w[list(S)], v[list(S)], a[list(S)], b[list(S)])))
            if val > best:
                best, bS = val, S
    return best, bS


def run_s43(n_inst=150, seed=4):
    rng = np.random.default_rng(seed)
    viol_eq, viol_lb, worst = 0, 0, 0.0
    for _ in range(n_inst):
        G = int(rng.integers(2, 9))
        v, a, b, w, _c = rand_instance(rng, G)
        B = 10 ** rng.uniform(-1, 3)
        gbest = max(Gset(S, B, w, v, a, b) for S in subsets(G))
        Cs = sorted({w[list(S)].sum() for S in subsets(G)}) + list(np.geomspace(w.min(), w.sum() * 2, 200))
        kp = max(KP_bruteforce(C, B, w, v, a, b)[0] for C in Cs)
        worst = max(worst, abs(gbest - kp) / gbest if gbest > 0 else 0)
        if kp > gbest * (1 + 1e-9):   # KP(C) is always achievable? G(S) >= sum h(B/C) -> max_C KP <= max G
            viol_eq += 1
        # any S with W(S) <= C has G(S) >= sum h_g(B/C)
        for S in list(subsets(G))[:60]:
            C = w[list(S)].sum() * rng.uniform(1, 3)
            if Gset(S, B, w, v, a, b) < np.sum(h(B / C, w[list(S)], v[list(S)], a[list(S)], b[list(S)])) * (1 - 1e-12):
                viol_lb += 1
    return dict(kp_exceeds_G=viol_eq, lb_violations=viol_lb, worst_rel_gap_maxG_vs_maxKP=worst, n=n_inst)


def run_s44(seed=5):
    w = np.array([100.0, 1, 1]); v = np.ones(3); a = np.ones(3); b = np.array([0.001, 1, 1]); B = 10.0
    g12, g012 = Gset((1, 2), B, w, v, a, b), Gset((0, 1, 2), B, w, v, a, b)
    rng = np.random.default_rng(seed)
    nonsub, nonsup, nonmono, trials = 0, 0, 0, 0
    ex_sub = ex_sup = None
    for _ in range(20000):
        G = int(rng.integers(3, 7))
        v_, a_, b_, w_, _c = rand_instance(rng, G)
        B_ = 10 ** rng.uniform(-1, 3)
        Sm = tuple(sorted(rng.choice(G, size=int(rng.integers(1, G - 1)), replace=False)))
        rest = [i for i in range(G) if i not in Sm]
        Tt = tuple(sorted(set(Sm) | set(rng.choice(rest, size=int(rng.integers(1, len(rest))) if len(rest) > 1 else 1, replace=False))))
        rest2 = [i for i in range(G) if i not in Tt]
        if not rest2:
            continue
        x = int(rng.choice(rest2))
        gS = Gset(Sm + (x,), B_, w_, v_, a_, b_) - Gset(Sm, B_, w_, v_, a_, b_)
        gT = Gset(Tt + (x,), B_, w_, v_, a_, b_) - Gset(Tt, B_, w_, v_, a_, b_)
        trials += 1
        if gT > gS * (1 + 1e-9) + 1e-12:
            nonsub += 1
            ex_sub = ex_sub or (Sm, Tt, x, B_, gS, gT)
        if gT < gS * (1 - 1e-9) - 1e-12:
            nonsup += 1
            ex_sup = ex_sup or (Sm, Tt, x, B_, gS, gT)
        if Gset(Sm + (x,), B_, w_, v_, a_, b_) < Gset(Sm, B_, w_, v_, a_, b_) - 1e-12:
            nonmono += 1
    return dict(G12=g12, G012=g012, trials=trials, nonsubmodular_instances=nonsub, nonsupermodular_instances=nonsup, nonmonotone_instances=nonmono)


def greedy_ratio(S, w, v, a, b, B):
    """Per-capacity solution used in S4.6: fractional-knapsack-like ratio rule at capacity C (best single or ratio prefix)."""
    pass


def run_s46(n_inst=120, seed=6, delta=0.25):
    rng = np.random.default_rng(seed)
    worst1, worst_ratio, viol_dp = np.inf, np.inf, 0
    for _ in range(n_inst):
        G = int(rng.integers(3, 9))
        v, a, b, w, _c = rand_instance(rng, G)
        B = 10 ** rng.uniform(-1, 3)
        opt = max(Gset(S, B, w, v, a, b) for S in subsets(G))
        # grid C_j = w_min (1+delta)^j up to sum w ; beta = 1 (exact KP) -> 1/(1+delta)
        Cs = []
        j = 0
        while w.min() * (1 + delta) ** j <= w.sum() * (1 + delta):
            Cs.append(w.min() * (1 + delta) ** j)
            j += 1
        best1, best_r = 0.0, 0.0
        for C in Cs:
            val, S = KP_bruteforce(C, B, w, v, a, b)
            if S:
                best1 = max(best1, Gset(S, B, w, v, a, b))  # evaluate the set at its own capacity
            # ratio rule at capacity C: items with W <= C sorted by h_g(B/C)/w_g, greedy prefix vs best single item
            items = [g for g in range(G) if w[g] <= C]
            if items:
                hv = {g: float(h(B / C, w[g], v[g], a[g], b[g])) for g in items}
                order = sorted(items, key=lambda g: -hv[g] / w[g])
                tot, pref = 0.0, []
                for g in order:
                    if w[pref + [g]].sum() <= C:
                        pref.append(g)
                single = max(items, key=lambda g: hv[g])
                cand = pref if sum(hv[g] for g in pref) >= hv[single] else [single]
                best_r = max(best_r, Gset(cand, B, w, v, a, b))
        worst1 = min(worst1, best1 / opt)
        worst_ratio = min(worst_ratio, best_r / opt)
        # integer weights: exact DP O(G W_all^2)
        wi = rng.integers(1, 12, G)
        vi = v
        Wall = int(wi.sum())
        best_dp = 0.0
        for C in range(1, Wall + 1):
            hv = h(B / C, wi.astype(float), vi, a, b)
            dp = np.zeros(C + 1)
            for g in range(G):
                for cap in range(C, wi[g] - 1, -1):
                    dp[cap] = max(dp[cap], dp[cap - wi[g]] + hv[g])
            best_dp = max(best_dp, dp.max())
        opt_i = max(Gset(S, B, wi.astype(float), vi, a, b) for S in subsets(G))
        viol_dp += int(abs(best_dp - opt_i) > 1e-9 * max(opt_i, 1e-12))
    return dict(min_ratio_exact_per_capacity=worst1, bound_1_over_1pdelta=1 / (1 + delta), min_ratio_rule=worst_ratio,
                bound_ratio_rule=1 / (2 * (1 + delta)), dp_mismatches=viol_dp, n=n_inst)


def run_s47(n_inst=400, seed=7):
    rng = np.random.default_rng(seed)
    lp_mis, thr_viol, trials = 0, 0, 0
    ex = None
    for _ in range(n_inst):
        G = int(rng.integers(3, 8))
        v, a, b, w, _c = rand_instance(rng, G)
        B = 10 ** rng.uniform(-1, 3)
        C = w.sum() * rng.uniform(0.2, 0.9)
        hv = h(B / C, w, v, a, b)
        res = linprog(-hv, A_ub=[w], b_ub=[C], bounds=[(0, 1)] * G, method="highs")
        order = np.argsort(-hv / w)
        cap, val = C, 0.0
        for g in order:
            take = min(1.0, cap / w[g])
            val += take * hv[g]
            cap -= take * w[g]
            if cap <= 1e-15:
                break
        lp_mis += int(abs(-res.fun - val) > 1e-8 * max(val, 1e-12))
        # S4.7b: exact optimum of max G(S): is it a threshold set of h_g(mu*)/w_g with mu* = B/W(S*)?
        best, Sb = -1, None
        for S in subsets(G):
            gv = Gset(S, B, w, v, a, b)
            if gv > best:
                best, Sb = gv, S
        mu = B / w[list(Sb)].sum()
        idx = h(mu, w, v, a, b) / w
        order = np.argsort(-idx)
        top = set(order[:len(Sb)].tolist())
        trials += 1
        if top != set(Sb):
            thr_viol += 1
            if ex is None:
                ex = (G, v.tolist(), a.tolist(), b.tolist(), w.tolist(), B, Sb)
    return dict(lp_vs_threshold_mismatches=lp_mis, exact_opt_not_threshold=thr_viol, trials=trials, example=ex)


def run_s48(ms=(4, 8, 16, 32)):
    out = []
    for m in ms:
        B = 1.0
        # gene 0: w=m^2, v=2.1, a=1, b=1/B ; genes 1..m: w=1, v=a=1, b=10m/B
        w = np.array([m ** 2] + [1.0] * m)
        v = np.array([2.1] + [1.0] * m)
        a = np.ones(m + 1)
        b = np.array([1 / B] + [10 * m / B] * m)
        # forward greedy: add the gene with the best resulting G; stop when no gain
        S, cur = [], 0.0
        while True:
            best, bg = cur, None
            for g in range(m + 1):
                if g in S:
                    continue
                val = Gset(S + [g], B, w, v, a, b)
                if val > best + 1e-15:
                    best, bg = val, g
            if bg is None:
                break
            S.append(bg)
            cur = best
        # exact optimum by symmetry: choose (with/without gene 0, k of the identical genes)
        opt = max(max(Gset([0] * flag + list(range(1, k + 1)), B, w, v, a, b) for flag in (0, 1) for k in range(0, m + 1) if flag + k > 0), 0)
        out.append(dict(m=m, greedy=cur, optimum=opt, ratio=cur / opt, plan_ratio_bound=12.1 * 11 / (10 * m)))
    return out


if __name__ == "__main__":
    print("S4.1 scalar", run_s41())
    print("S4.1 matrix", run_s41_matrix())
    print("S4.2", run_s42())
    print("S4.3", run_s43())
    print("S4.4", run_s44())
    print("S4.6", run_s46())
    r = run_s47()
    print("S4.7", {k: v for k, v in r.items() if k != "example"}, "\nexample:", r["example"])
    for row in run_s48():
        print("S4.8", row)


# ---------------------------------------------------------------- S4.5a reduction check, S4.5b exploration
def run_s45a(n_inst=300, seed=11):
    """Subset Sum -> panel problem with two-piece linear risks (construction as stated in S4.5a)."""
    rng = np.random.default_rng(seed)
    mism = 0
    for _ in range(n_inst):
        k = int(rng.integers(2, 9))
        s = rng.integers(1, 16, k)
        tau = int(rng.integers(1, s.sum()))
        solvable = any(sum(c) == tau for r in range(0, k + 1) for c in itertools.combinations(s, r))
        w = np.concatenate([[1.0], s.astype(float)])           # gene 0 first
        R0 = np.concatenate([[2.0], s.astype(float)])           # R_g(0)
        slope = np.concatenate([[2.0], np.ones(k)])             # R_g(n) = max(R_g(0) - slope n, 0)
        Bgt = tau + 1.0
        gam = tau + 2.0

        def Gs(S):
            S = list(S)
            W = w[S].sum()
            mu = Bgt / W
            return float(sum(R0[g] - max(R0[g] - slope[g] * mu * w[g], 0.0) for g in S))
        best = max(Gs(S) for S in subsets(k + 1))
        mism += int((best >= gam - 1e-9) != solvable)
    return dict(mismatches=mism, n=n_inst)


def run_s45b_explore(n_inst=300, seed=12):
    """OPEN statement: no verdict. Report how often simple rules reach the exact optimum on Fisher-form scalar instances."""
    rng = np.random.default_rng(seed)
    res = dict(n=0, fwd_greedy_opt=0, thr_opt=0, worst_fwd=1.0, worst_thr=1.0)
    for _ in range(n_inst):
        G = int(rng.integers(3, 9))
        v, a, b, w, _c = rand_instance(rng, G)
        B = 10 ** rng.uniform(-1, 3)
        opt, Sb = max((Gset(S, B, w, v, a, b), S) for S in subsets(G))
        S, cur = [], 0.0
        while True:
            best, bg = cur, None
            for g in range(G):
                if g in S:
                    continue
                val = Gset(S + [g], B, w, v, a, b)
                if val > best + 1e-15:
                    best, bg = val, g
            if bg is None:
                break
            S.append(bg)
            cur = best
        # best threshold set over mu on the capacity grid
        thr = 0.0
        for C in np.geomspace(w.min(), w.sum(), 60):
            idx = h(B / C, w, v, a, b) / w
            order = np.argsort(-idx)
            for m in range(1, G + 1):
                thr = max(thr, Gset(order[:m], B, w, v, a, b))
        res["n"] += 1
        res["fwd_greedy_opt"] += int(cur >= opt * (1 - 1e-9))
        res["thr_opt"] += int(thr >= opt * (1 - 1e-9))
        res["worst_fwd"] = min(res["worst_fwd"], cur / opt)
        res["worst_thr"] = min(res["worst_thr"], thr / opt)
    return res
