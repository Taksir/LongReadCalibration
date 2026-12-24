"""Panel and allocation policies for targeted long-read design (used by the simulation and the SG-NEx experiment).

Every policy takes a `Design` (per-gene inputs known at design time) and a panel size k and returns the indices of
the panel genes, or None for "no panel" (untargeted). Nothing in this module draws data; it sees only the design.

Reads. With a panel S the on-target reads split among panel genes in proportion to the weights w_g = e_g * rho_g
(capture efficiency times molecule share), so a panel gene gets n_g(S) = B_on w_g / W(S) reads, W(S) = sum_S w_g
(statement S4.3). The fixed panel size k is an extra constraint (a probe budget) that the theory does
not cover: S4.6 has no cardinality limit. `voi_capacity` therefore uses the capacity grid of S4.6 with a
cardinality-aware ratio and value rule, then a local search on the exact panel gain. It is a heuristic with no
approximation guarantee; tests compare it with brute force on small instances.

Policies
  none         no panel; reads follow expression (handled by the caller: panel is None)
  uniform      k genes drawn uniformly
  K            k largest miniQuant-code K
  K_expr       k largest K among genes whose design expression is at or above the q-quantile
  expr         k largest molecule share
  invvar       k largest current Fisher-form risk tr(J0^-1) (posterior variance of the short-read fit, Laplace form)
  voi_first    k largest exact one-read value Delta_1 (S2.1), expression aware
  lowdepth     k genes with the fewest short reads at design time (design.extra["nS"]); added 2026-12-11
  voi_capacity capacity-grid panel on the Fisher-form gain (S4.3, S4.6); the main value-of-information policy
  oracle       the same algorithm as voi_capacity, handed a Design built from the true usage and depth
  free_allocation   reference only: water-filling over genes (S4.1), no capture constraint
"""
from dataclasses import dataclass, field

import numpy as np


@dataclass
class Design:
    """Per-gene design inputs. All arrays have length G (genes) except c and m, which are G x Tmax (zero padded).

    K        miniQuant-code K-value (annotation only)
    rho      molecule share, nonnegative, sums to 1 over the universe (design estimate)
    cap      capture efficiency e_g (design assumption)
    R0       current Fisher-form risk tr(J0^-1)
    c, m     risk curve: R_g(n) = sum_i c_gi / (1 + n m_gi)
    delta1   exact one-read value (S2.1)
    """
    K: np.ndarray
    rho: np.ndarray
    cap: np.ndarray
    R0: np.ndarray
    c: np.ndarray
    m: np.ndarray
    delta1: np.ndarray
    extra: dict = field(default_factory=dict)

    @property
    def G(self):
        return len(self.K)

    @property
    def w(self):
        return self.cap * self.rho

    def risk(self, n, idx=None):
        """R_g(n_g); n scalar or array aligned with idx (default all genes)."""
        c, m = (self.c, self.m) if idx is None else (self.c[idx], self.m[idx])
        n = np.asarray(n, float)
        if n.ndim == 0:
            return (c / (1.0 + n * m)).sum(1)
        return (c / (1.0 + n[:, None] * m)).sum(1)


def pack_curves(cs, ms):
    """Zero-pad lists of per-gene (c, m) vectors to G x Tmax."""
    Tm = max(len(c) for c in cs)
    C = np.zeros((len(cs), Tm))
    M = np.zeros((len(cs), Tm))
    for i, (c, m) in enumerate(zip(cs, ms)):
        C[i, :len(c)] = c
        M[i, :len(m)] = m
    return C, M


def _topk(score, k, mask=None):
    s = np.asarray(score, float).copy()
    if mask is not None:
        s[~mask] = -np.inf
    # stable: ties broken by lower index
    order = np.lexsort((np.arange(len(s)), -s))
    sel = order[:k]
    return np.sort(sel[np.isfinite(s[sel])])


def pol_uniform(d, k, rng):
    return np.sort(rng.choice(d.G, size=k, replace=False))


def pol_K(d, k):
    return _topk(d.K, k)


def pol_K_expr(d, k, q=0.5):
    """k largest K among genes with molecule share at or above the q-quantile of the universe.
    If fewer than k genes pass the filter, the filter is relaxed to the k genes of largest share."""
    thr = np.quantile(d.rho, q)
    mask = d.rho >= thr
    if mask.sum() < k:
        mask = np.zeros(d.G, bool)
        mask[np.argsort(-d.rho, kind="stable")[:k]] = True
    return _topk(d.K, k, mask)


def pol_expr(d, k):
    return _topk(d.rho, k)


def pol_invvar(d, k):
    return _topk(d.R0, k)


def pol_voi_first(d, k):
    return _topk(d.delta1, k)


def pol_lowdepth(d, k):
    """k genes with the fewest short reads at design time (ties: lower index). Needs d.extra["nS"].
    A baseline with no read model: it asks whether depth alone explains the gain of the value panels."""
    return _topk(-np.asarray(d.extra["nS"], float), k)


def panel_gain(d, S, B_on):
    """Fisher-form gain G(S) = sum_{g in S} [R_g(0) - R_g(B_on w_g / W(S))] (S4.3)."""
    S = np.asarray(S, int)
    if len(S) == 0:
        return 0.0
    w = d.w[S]
    mu = B_on / w.sum()
    return float((d.R0[S] - d.risk(mu * w, S)).sum())


def _gain_all(d, mu):
    """h_g(mu) for all genes: R_g(0) - R_g(mu w_g)."""
    return d.R0 - d.risk(mu * d.w)


def _scan(order, w, cap, k):
    sel, W = [], 0.0
    for g in order:
        if W + w[g] <= cap * (1 + 1e-12):
            sel.append(g)
            W += w[g]
            if len(sel) == k:
                break
    return np.array(sel, int)


def _polish(d, S, k, B_on, max_iter=60):
    """Local search on the exact gain. Each step takes the best improving deletion first, otherwise the
    best improving addition, and repeats while the gain improves (at most max_iter steps). There is no swap move."""
    S = list(map(int, S))
    inS = np.zeros(d.G, bool)
    inS[S] = True
    best = panel_gain(d, np.array(S), B_on)
    w = d.w
    for _ in range(max_iter):
        improved = False
        Sa = np.array(S)
        W = w[Sa].sum()
        # removal of one gene
        if len(S) > 1:
            Wm = W - w[Sa]
            mus = B_on / Wm
            # gain without gene j: sum over h in S\j of h_h(mus_j)
            tot = np.empty(len(S))
            for j in range(len(S)):
                keep = np.ones(len(S), bool)
                keep[j] = False
                idx = Sa[keep]
                tot[j] = (d.R0[idx] - d.risk(mus[j] * w[idx], idx)).sum()
            j = int(np.argmax(tot))
            if tot[j] > best * (1 + 1e-12):
                best = float(tot[j])
                inS[Sa[j]] = False
                S.pop(j)
                improved = True
                continue
        # addition of one gene
        if len(S) < k:
            cand = np.nonzero(~inS)[0]
            Wp = W + w[cand]
            mus = B_on / Wp
            tot = np.empty(len(cand))
            for i, g in enumerate(cand):
                idx = np.append(Sa, g)
                tot[i] = (d.R0[idx] - d.risk(mus[i] * w[idx], idx)).sum()
            i = int(np.argmax(tot))
            if tot[i] > best * (1 + 1e-12):
                best = float(tot[i])
                inS[cand[i]] = True
                S.append(int(cand[i]))
                improved = True
                continue
        if not improved:
            break
    return np.sort(np.array(S, int)), best


def voi_capacity(d, k, B_on, delta=0.05, polish=True, return_info=False):
    """Capacity-grid panel (S4.6) with a cardinality limit k. For each capacity C_j = w_min (1+delta)^j the knapsack
    'maximise sum h_g(B_on/C_j) subject to W(S) <= C_j, |S| <= k' is solved heuristically (ratio order, value order,
    best single gene); the candidate with the largest exact gain G(S) over all j is kept and polished by local search."""
    w = d.w
    ok = w > 0
    wmin, Wall = w[ok].min(), w[ok].sum()
    J = int(np.ceil(np.log(Wall / wmin) / np.log1p(delta))) + 1
    best_S, best_G = None, -1.0
    cands = []
    for j in range(J + 1):
        C = wmin * (1 + delta) ** j
        h = _gain_all(d, B_on / C)
        h = np.where(ok & (w <= C), h, -np.inf)
        ratio = np.where(np.isfinite(h), h / np.where(ok, w, 1.0), -np.inf)
        for order in (np.argsort(-ratio, kind="stable"), np.argsort(-h, kind="stable")):
            order = order[np.isfinite(h[order])]
            S = _scan(order, w, C, k)
            if len(S):
                cands.append(S)
        g1 = int(np.argmax(h))
        if np.isfinite(h[g1]):
            cands.append(np.array([g1]))
    seen = set()
    for S in cands:
        key = tuple(np.sort(S))
        if key in seen:
            continue
        seen.add(key)
        gS = panel_gain(d, S, B_on)
        if gS > best_G:
            best_S, best_G = np.sort(S), gS
    if polish and best_S is not None:
        best_S, best_G = _polish(d, best_S, k, B_on)
    if return_info:
        return best_S, dict(gain=best_G, n_candidates=len(seen), grid=J + 1)
    return best_S


def free_allocation(d, B, tol=1e-10):
    """Reference allocation without a capture constraint (S4.1, unit cost): n_g >= 0, sum n_g = B, minimising
    sum_g R_g(n_g) by bisection on the multiplier lambda. R'(n) = -sum_i c_i m_i / (1 + n m_i)^2."""
    c, m = d.c, d.m

    def delta_at(n):
        return (c * m / (1.0 + n[:, None] * m) ** 2).sum(1)

    def n_of(lam):
        lo = np.zeros(d.G)
        hi = np.full(d.G, 1.0)
        # grow hi until delta(hi) <= lam
        for _ in range(200):
            bad = delta_at(hi) > lam
            if not bad.any():
                break
            hi = np.where(bad, hi * 2.0, hi)
        d0 = delta_at(lo)
        zero = d0 <= lam
        for _ in range(100):
            mid = (lo + hi) / 2
            up = delta_at(mid) > lam
            lo = np.where(up, mid, lo)
            hi = np.where(up, hi, mid)
        n = (lo + hi) / 2
        return np.where(zero, 0.0, n)

    d0max = float(delta_at(np.zeros(d.G)).max())
    lo_l, hi_l = np.log(d0max) - 140.0, np.log(d0max)
    for _ in range(120):
        mid = (lo_l + hi_l) / 2
        if n_of(np.exp(mid)).sum() > B:
            lo_l = mid
        else:
            hi_l = mid
        if hi_l - lo_l < tol:
            break
    hi = np.exp(hi_l)
    return n_of(hi)


def round_allocation(n, B):
    """Integer allocation summing to B (floor plus largest remainders)."""
    n = np.asarray(n, float)
    f = np.floor(n).astype(int)
    rest = int(round(B)) - int(f.sum())
    if rest > 0:
        frac = n - f
        add = np.argsort(-frac, kind="stable")[:rest]
        f[add] += 1
    return f
