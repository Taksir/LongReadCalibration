"""C1: Fisher form I_x = G' diag(p)^-1 G and its use as the variance of the fitted usage.

Checks
  (a) closed form vs covariance of the score computed from finite differences (identity).
  (b) Monte Carlo: MSE of the EM maximum-likelihood fit vs tr(J^-1), J = n_S I_S + n_L I_L.
  (c) Monte Carlo, Dirichlet-MAP with the prior centred at the truth: MSE vs sandwich tr(J^-1 I J^-1).
  (d) Bayes risk with theta drawn from the prior: MSE of MAP vs E tr(J(theta)^-1).
Seeds are fixed. Asymptotic regime flag: max_t sd_t/theta_t < 0.2 from the formula (set before looking at data).
"""
from __future__ import annotations

import sys

import numpy as np

from lib import fisher as F, mc, scen
from lib.quantities import GeneQ
from lib.runner import Table

REL_TOL_IDENTITY = 1e-5  # fixed in advance


def subset(kind, n):
    m = scen.matrices(kind)
    idx = np.linspace(0, len(m) - 1, n).astype(int)
    return [m[i] for i in idx]


def check_identity(genes_, seed=7):
    rng = np.random.default_rng(seed)
    worst = 0.0
    for g in genes_:
        for prof in scen.PROFILES:
            th = scen.theta_profile(g["T"], prof, rng)
            Q = F.tangent_basis(g["T"])
            for A in (g["A_S"], g["A_L"]):
                I1 = F.fisher_one_read(A, th, Q)
                I2 = F.fisher_by_score(A, th, Q)
                worst = max(worst, np.abs(I1 - I2).max() / np.abs(I1).max())
    return worst


def run_mc(genes_, name, R=200, seed=11, depths=(100, 1000, 10000, 100000), lr=0.1, prior_kappa=50.0):
    tab = Table(name, ["unit", "gene", "T", "profile", "nS", "nL", "mode", "formula", "mc", "se",
                       "ratio", "rel_dev_se", "asym", "maxcv", "iters", "cond"])
    for gi, g in enumerate(genes_):
        unit = g["id"]
        if unit in tab.done:
            continue
        rng = np.random.default_rng(seed + gi)
        rows = []
        for prof in scen.PROFILES:
            th = scen.theta_profile(g["T"], prof, rng)
            q = GeneQ(g, th)
            for nS in depths:
                for nL in (0, int(nS * lr)):
                    J = q.J(nS, nL)
                    w = np.linalg.eigvalsh(J)
                    if w[0] < 1e-12 * w[-1]:
                        rows.append(dict(gene=unit, T=g["T"], profile=prof, nS=nS, nL=nL, mode="mle",
                                         formula=np.inf, cond=np.inf))
                        continue
                    cov = np.linalg.inv(J)
                    sd = np.sqrt(np.diag(g_Q(q.Q, cov)))
                    maxcv = float(np.max(sd / th))
                    f = float(np.trace(cov))
                    m, se, _, it = mc.mc_mse(g["A_S"], g["A_L"], th, nS, nL, R, rng, iters=2000, tol=1e-9)
                    rows.append(dict(gene=unit, T=g["T"], profile=prof, nS=nS, nL=nL, mode="mle", formula=f, mc=m,
                                     se=se, ratio=m / f, rel_dev_se=(m - f) / se, asym=int(maxcv < 0.2),
                                     maxcv=maxcv, iters=it, cond=w[-1] / w[0]))
                    # MAP with Dirichlet prior centred at truth: alpha - 1 = kappa * theta
                    alpha = 1.0 + prior_kappa * th
                    Lam0 = prior_kappa * q.Q.T @ (q.Q / th[:, None])
                    I_data = nS * q.IS + nL * q.IL
                    Jp = I_data + Lam0
                    Jpi = np.linalg.inv(Jp)
                    f2 = float(np.trace(Jpi @ I_data @ Jpi))
                    sd2 = np.sqrt(np.diag(g_Q(q.Q, Jpi @ I_data @ Jpi)))
                    m2, se2, _, it2 = mc.mc_mse(g["A_S"], g["A_L"], th, nS, nL, R, rng, alpha=alpha,
                                                iters=2000, tol=1e-9)
                    rows.append(dict(gene=unit, T=g["T"], profile=prof, nS=nS, nL=nL, mode="map_sandwich",
                                     formula=f2, mc=m2, se=se2, ratio=m2 / f2, rel_dev_se=(m2 - f2) / se2,
                                     asym=int(np.max(sd2 / th) < 0.2), maxcv=float(np.max(sd2 / th)),
                                     iters=it2, cond=np.linalg.cond(Jp)))
        tab.add(unit, rows)
    return tab.read()


def g_Q(Q, M):
    return Q @ M @ Q.T


def run_bayes(genes_, name, R=300, seed=13, depths=(1000, 10000), lr=0.1, kappa=50.0):
    """theta ~ Dirichlet(1 + kappa*theta0); MAP vs E tr(J(theta)^-1) with J = I_data + Lam0(theta)."""
    tab = Table(name, ["unit", "gene", "T", "nS", "nL", "formula", "mc", "se", "ratio"])
    for gi, g in enumerate(genes_):
        unit = g["id"]
        if unit in tab.done:
            continue
        rng = np.random.default_rng(seed + gi)
        T = g["T"]
        th0 = scen.theta_profile(T, "skewed", rng)
        alpha = 1.0 + kappa * th0 * T  # concentration kappa*T around th0
        Q = F.tangent_basis(T)
        rows = []
        for nS in depths:
            nL = int(nS * lr)
            f_list, e_list = [], []
            ths = rng.dirichlet(alpha, size=R)
            cS = np.stack([rng.multinomial(nS, g["A_S"] @ t) for t in ths])
            cL = np.stack([rng.multinomial(nL, g["A_L"] @ t) for t in ths])
            thh, _ = mc.em_batch(g["A_S"], g["A_L"], cS, cL, alpha=alpha, iters=2000, tol=1e-9)
            e2 = ((thh - ths) ** 2).sum(1)
            for t in ths:
                IS = F.fisher_one_read(g["A_S"], t, Q)
                IL = F.fisher_one_read(g["A_L"], t, Q)
                Lam0 = Q.T @ (Q * ((alpha - 1) / t ** 2)[:, None])
                J = nS * IS + nL * IL + Lam0
                f_list.append(np.trace(np.linalg.inv(J)))
            f = float(np.mean(f_list))
            rows.append(dict(gene=unit, T=T, nS=nS, nL=nL, formula=f, mc=float(e2.mean()),
                             se=float(e2.std(ddof=1) / np.sqrt(R)), ratio=float(e2.mean() / f)))
        tab.add(unit, rows)
    return tab.read()


if __name__ == "__main__":
    full = len(sys.argv) > 1 and sys.argv[1] == "full"
    n_rand, n_real = (15, 15) if full else (6, 6)
    R = 400 if full else 200
    gs = subset("random", n_rand) + subset("real", n_real)
    print("identity worst rel err", check_identity(gs))
    df = run_mc(gs, "c1_fisher_mc.tsv", R=R)
    print(df.groupby(["mode", "asym"]).ratio.describe())
    run_bayes(gs[: (8 if full else 4)] + gs[-(8 if full else 4):], "c1_bayes.tsv")
