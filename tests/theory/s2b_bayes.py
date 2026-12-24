"""S2.4 (van Trees bound), S2.5a/b (Bayes risk monotone, Dirichlet closed form), S2.6 (trend, OPEN).

Exact posterior on a grid of the simplex (T = 2 or 3), prior Dirichlet(alpha) with all alpha > 2, theory model
(short reads p^S = A phi(theta), long reads p^L = B theta). W = I.
"""
from __future__ import annotations

from math import lgamma

import numpy as np
from scipy.special import gammaln

from lib import fisher as F, scen
from lib.runner import Table
from lib.tmodel import TheoryGene


def simplex_grid(T, step):
    if T == 2:
        g = np.arange(step / 2, 1, step)
        return np.stack([g, 1 - g], 1)
    pts = []
    k = int(round(1 / step))
    for i in range(1, k):
        for j in range(1, k - i):
            pts.append((i * step, j * step, 1 - (i + j) * step))
    return np.array(pts)


def dirichlet_logpdf(th, alpha):
    return gammaln(alpha.sum()) - gammaln(alpha).sum() + ((alpha - 1) * np.log(th)).sum(1)


class BayesSetup:
    def __init__(self, tg: TheoryGene, alpha, step=None):
        self.tg, self.alpha = tg, np.asarray(alpha, float)
        T = tg.T
        step = step or (0.0005 if T == 2 else 0.01)
        self.TH = simplex_grid(T, step)
        lw = dirichlet_logpdf(self.TH, self.alpha)
        w = np.exp(lw - lw.max())
        self.w = w / w.sum()
        self.PS = (tg.A @ np.stack([tg.phi(t) for t in self.TH], 1))  # C_S x G
        self.PL = tg.B @ self.TH.T
        self.lPS, self.lPL = np.log(np.maximum(self.PS, 1e-300)), np.log(np.maximum(self.PL, 1e-300))
        self.IS = np.stack([tg.IS(t) for t in self.TH])
        self.IL = np.stack([tg.IL(t) for t in self.TH])
        self.Ibar_S = np.tensordot(self.w, self.IS, 1)
        self.Ibar_L = np.tensordot(self.w, self.IL, 1)
        a0 = self.alpha.sum()
        U = tg.Q
        self.J_pi = (a0 - 1) * (a0 - 2) * U.T @ np.diag(1 / (self.alpha - 2)) @ U

    def bayes_risk(self, nS, n, R, rng, cS_cL=None):
        idx = rng.choice(len(self.w), size=R, p=self.w)
        cS = np.stack([rng.multinomial(nS, self.PS[:, i]) for i in idx]) if nS else np.zeros((R, self.PS.shape[0]))
        cL = np.stack([rng.multinomial(n, self.PL[:, i]) for i in idx]) if n else np.zeros((R, self.PL.shape[0]))
        ll = np.log(self.w)[None, :] + cS @ self.lPS + cL @ self.lPL
        ll -= ll.max(1, keepdims=True)
        post = np.exp(ll)
        post /= post.sum(1, keepdims=True)
        m = post @ self.TH
        var = post @ (self.TH ** 2) - m ** 2
        v = var.sum(1)
        return float(v.mean()), float(v.std(ddof=1) / np.sqrt(R))


def run_s24(name="s2_4_vantrees.tsv", R=3000, n_genes=10):
    tab = Table(name, ["unit", "gene", "T", "alpha", "nS", "n", "B_mc", "se", "bound", "ratio", "gap_over_se"])
    for T in (2, 3):
        genes = [g for g in scen.matrices("random", "single_end") if g["T"] == T][:n_genes]
        genes += [g for g in scen.matrices("real", "single_end") if g["T"] == T][:n_genes]
        for gi, g in enumerate(genes):
            unit = f"T{T}:{g['id']}"
            if unit in tab.done:
                continue
            tg = TheoryGene(g)
            rng = np.random.default_rng(6000 + gi)
            rows = []
            for alpha in (np.full(T, 3.0), np.array([3.0, 5.0, 4.0][:T])):
                bs = BayesSetup(tg, alpha)
                for nS, n in [(0, 0), (0, 5), (20, 0), (20, 5), (100, 20), (1000, 100)]:
                    Jtot = nS * bs.Ibar_S + n * bs.Ibar_L + bs.J_pi
                    bound = float(np.trace(np.linalg.inv(Jtot)))
                    b, se = bs.bayes_risk(nS, n, R, rng)
                    rows.append(dict(gene=g["id"], T=T, alpha="/".join(map(str, alpha)), nS=nS, n=n, B_mc=b, se=se,
                                     bound=bound, ratio=b / bound, gap_over_se=(b - bound) / se))
            tab.add(unit, rows)
    return tab.read()


def run_s25a(name="s2_5a_monotone.tsv", R=4000, n_genes=8):
    tab = Table(name, ["unit", "gene", "T", "nS", "n", "B_n", "B_n1", "diff", "se_diff", "diff_over_se"])
    for T in (2, 3):
        genes = [g for g in scen.matrices("random", "single_end") if g["T"] == T][:n_genes]
        for gi, g in enumerate(genes):
            unit = f"T{T}:{g['id']}"
            if unit in tab.done:
                continue
            tg = TheoryGene(g)
            rng = np.random.default_rng(7000 + gi)
            bs = BayesSetup(tg, np.full(T, 3.0))
            rows = []
            for nS in (0, 20):
                nmax = 12
                idx = rng.choice(len(bs.w), size=R, p=bs.w)
                cS = np.stack([rng.multinomial(nS, bs.PS[:, i]) for i in idx]) if nS else np.zeros((R, bs.PS.shape[0]))
                # long reads drawn one at a time so that B(n) and B(n+1) share data
                seq = np.stack([rng.choice(bs.PL.shape[0], size=nmax, p=bs.PL[:, i] / bs.PL[:, i].sum()) for i in idx])
                cum = np.zeros((R, bs.PL.shape[0]))
                vs = []
                for n in range(nmax + 1):
                    if n > 0:
                        np.add.at(cum, (np.arange(R), seq[:, n - 1]), 1)
                    ll = np.log(bs.w)[None, :] + cS @ bs.lPS + cum @ bs.lPL
                    ll -= ll.max(1, keepdims=True)
                    post = np.exp(ll)
                    post /= post.sum(1, keepdims=True)
                    m = post @ bs.TH
                    vs.append(((post @ bs.TH ** 2) - m ** 2).sum(1))
                for n in range(nmax):
                    d = vs[n + 1] - vs[n]
                    rows.append(dict(gene=g["id"], T=T, nS=nS, n=n, B_n=vs[n].mean(), B_n1=vs[n + 1].mean(), diff=d.mean(),
                                     se_diff=d.std(ddof=1) / np.sqrt(R), diff_over_se=d.mean() / (d.std(ddof=1) / np.sqrt(R))))
            tab.add(unit, rows)
    return tab.read()


def dirmult_B(alpha, n):
    """Exact B(n) for full-length long reads only (B = I): enumerate counts, Dirichlet-multinomial pmf."""
    alpha = np.asarray(alpha, float)
    a0 = alpha.sum()
    T = len(alpha)

    def comps(n, k):
        if k == 1:
            yield (n,)
            return
        for i in range(n + 1):
            for r in comps(n - i, k - 1):
                yield (i,) + r
    tot = 0.0
    for c in comps(n, T):
        c = np.array(c, float)
        lp = lgamma(n + 1) - gammaln(c + 1).sum() + lgamma(a0) - lgamma(a0 + n) + (gammaln(alpha + c) - gammaln(alpha)).sum()
        a = alpha + c
        tot += np.exp(lp) * (a * (a.sum() - a) / (a.sum() ** 2 * (a.sum() + 1))).sum()
    return tot


def run_s25b():
    out = []
    rng = np.random.default_rng(8)
    worst = 0.0
    for alpha in ([1.5, 2.5], [3, 3, 3], [0.7, 1.2, 2.2], [2, 3, 4, 5], [1, 1, 1, 1, 1]):
        a0 = sum(alpha)
        B0 = sum(a * (a0 - a) for a in alpha) / (a0 ** 2 * (a0 + 1))
        for n in range(0, 9):
            ex = dirmult_B(alpha, n)
            fm = B0 * a0 / (a0 + n)
            worst = max(worst, abs(ex - fm) / fm)
            out.append(dict(alpha="/".join(map(str, alpha)), n=n, exact=ex, formula=fm, rel_err=abs(ex - fm) / fm))
    # Monte Carlo (independent of the Dirichlet-multinomial pmf): draw theta, counts, posterior variance sum
    mc_rows = []
    for alpha in ([3, 3, 3], [2, 3, 4, 5]):
        alpha = np.array(alpha, float)
        a0 = alpha.sum()
        B0 = (alpha * (a0 - alpha)).sum() / (a0 ** 2 * (a0 + 1))
        for n in (0, 3, 10, 50):
            R = 200000
            th = rng.dirichlet(alpha, size=R)
            c = np.stack([rng.multinomial(n, t) for t in th]) if n else np.zeros((R, len(alpha)))
            a = alpha + c
            v = (a * (a.sum(1, keepdims=True) - a) / (a.sum(1, keepdims=True) ** 2 * (a.sum(1, keepdims=True) + 1))).sum(1)
            mc_rows.append(dict(alpha="/".join(map(str, alpha)), n=n, mc=v.mean(), se=v.std(ddof=1) / np.sqrt(R), formula=B0 * a0 / (a0 + n)))
    return out, mc_rows, worst


def run_s26(name="s2_6_trend.tsv", R=1500, n_genes=8):
    tab = Table(name, ["unit", "gene", "T", "omega", "N", "profile", "N_times_mse", "se", "limit", "ratio"])
    genes = [g for g in scen.matrices("random", "single_end") if g["T"] == 2][:n_genes]
    for gi, g in enumerate(genes):
        unit = g["id"]
        if unit in tab.done:
            continue
        tg = TheoryGene(g)
        rng = np.random.default_rng(9000 + gi)
        bs = BayesSetup(tg, np.array([3.0, 3.0]))
        rows = []
        for th0 in ([0.5, 0.5], [0.8, 0.2]):
            th0 = np.array(th0)
            for omega in (0.5, 0.9):
                for N in (100, 1000, 10000, 100000):
                    nS, n = int(omega * N), N - int(omega * N)
                    lim = float(np.trace(np.linalg.inv(omega * tg.IS(th0) + (1 - omega) * tg.IL(th0))))
                    pS, pL = tg.pS(th0), tg.pL(th0)
                    cS = rng.multinomial(nS, pS, size=R)
                    cL = rng.multinomial(n, pL, size=R)
                    ll = np.log(bs.w)[None, :] + cS @ bs.lPS + cL @ bs.lPL
                    ll -= ll.max(1, keepdims=True)
                    post = np.exp(ll)
                    post /= post.sum(1, keepdims=True)
                    est = post @ bs.TH
                    e2 = ((est - th0[None, :]) ** 2).sum(1) * N
                    rows.append(dict(gene=g["id"], T=2, omega=omega, N=N, profile=f"th1={th0[0]}", N_times_mse=e2.mean(),
                                     se=e2.std(ddof=1) / np.sqrt(R), limit=lim, ratio=e2.mean() / lim))
        tab.add(unit, rows)
    return tab.read()


if __name__ == "__main__":
    d = run_s24()
    print("S2.4: n", len(d), "min ratio", d.ratio.min(), "min gap/se", d.gap_over_se.min(), "violations(<-3se)", (d.gap_over_se < -3).sum())
    d = run_s25a()
    print("S2.5a: n", len(d), "max diff/se", d.diff_over_se.max(), "n(diff>3se)", (d.diff_over_se > 3).sum())
    ex, mc, w = run_s25b()
    print("S2.5b: worst rel err exact", w)
    for r in mc:
        print(r)
    d = run_s26()
    print(d.groupby(["omega", "N"]).ratio.describe()[["count", "mean", "min", "max"]])
