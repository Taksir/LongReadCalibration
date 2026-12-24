"""C2: value of a long read.

(a) identity:  Delta(n) = tr(W J^-1 I_L J^-1) = -dR/dn  (finite difference of R in real-valued n_L).
(b) convexity sandwich:  Delta(n) >= R(n) - R(n+1) >= Delta(n+1).
(c) exact expected posterior decrement from ONE actual read (observed information, enumerated over
    classes) divided by Delta(n).  Jensen predicts ratio <= 1.
(d) tail slope: d log Delta / d log n_L -> -2 when long reads dominate the information (conjectured).
Prior: Lam0 = 1 * I (tangent), fixed in advance.
"""
from __future__ import annotations

import sys

import numpy as np

from lib import fisher as F, scen
from lib.quantities import GeneQ
from lib.runner import Table

LAM0 = 1.0
NS = (10, 100, 1000, 10000, 100000)
NL = (0, 1, 10, 100, 1000, 10000)


def run(kinds=("random", "real"), setting="default", name="c2_value.tsv", W_kinds=("identity", "relative"), max_genes=None):
    tab = Table(name, ["unit", "set", "gene", "T", "profile", "W", "nS", "nL", "R", "delta", "fd_rel_err",
                       "sandwich_ok", "dec_one", "exact_over_delta", "tail_slope", "il_rank", "asym"])
    for kind in kinds:
        for gi, g in enumerate(scen.matrices(kind, setting)[:max_genes]):
            unit = f"{kind}:{setting}:{g['id']}"
            if unit in tab.done:
                continue
            rng = np.random.default_rng(1000 + gi)
            rows = []
            for prof in scen.PROFILES:
                th = scen.theta_profile(g["T"], prof, rng)
                for Wk in W_kinds:
                    q = GeneQ(g, th, lam0=LAM0, W_kind=Wk)
                    il_rank = int(np.sum(np.linalg.eigvalsh(q.IL) > 1e-10 * np.linalg.eigvalsh(q.IL)[-1]))
                    for nS in NS:
                        for nL in NL:
                            J = q.J(nS, nL)
                            R0 = F.risk(J, q.W)
                            d = F.value_derivative(J, q.IL, q.W)
                            # Richardson-extrapolated central difference; step small against the scale of J;
                            # n_L may go slightly negative (analytic extension of R in n_L)
                            lmn, lmx = np.linalg.eigvalsh(J)[0], max(np.linalg.eigvalsh(q.IL)[-1], 1e-300)
                            h = 0.05 * min(max(nL, 1.0), lmn / lmx)
                            Dh = lambda hh: (F.risk(q.J(nS, nL + hh), q.W) - F.risk(q.J(nS, nL - hh), q.W)) / (2 * hh)
                            fd = (4 * Dh(h / 2) - Dh(h)) / 3
                            cvs = np.sqrt(np.diag(q.Q @ np.linalg.inv(J) @ q.Q.T)) / th
                            rel = abs(-fd - d) / abs(d)
                            dec = R0 - F.risk(q.J(nS, nL + 1), q.W)
                            d1 = q.delta(nS, nL + 1)
                            sand = int(d * (1 + 1e-9) >= dec >= d1 * (1 - 1e-9))
                            one = F.expected_posterior_decrement(J, g["A_L"], th, q.Q, q.W)
                            slope = np.nan
                            if nS == 1000 and nL == 10000:
                                a, b = q.delta(nS, 1e6), q.delta(nS, 1e6 * 1.01)
                                slope = np.log(b / a) / np.log(1.01)
                            rows.append(dict(set=kind, gene=g["id"], T=g["T"], profile=prof, W=Wk, nS=nS, nL=nL,
                                             R=R0, delta=d, fd_rel_err=rel, sandwich_ok=sand, dec_one=dec,
                                             exact_over_delta=one / d, tail_slope=slope, il_rank=il_rank, asym=int(cvs.max() < 0.2)))
            tab.add(unit, rows)
    return tab.read()


def run_exact_T2(name="c2_exact_T2.tsv", R=3000, seed=99, nS_list=(10, 30, 100, 1000), nL_list=(0, 3, 10, 30, 100, 1000), n_genes=12):
    """Exact Bayesian preposterior variance (grid posterior, uniform prior on theta_1) for two-isoform genes,
    versus E_theta[ tr J(theta)^-1 ] with Lam0 = 0.  Tests the formula where asymptotics may fail."""
    tab = Table(name, ["unit", "gene", "nS", "nL", "exact", "se", "formula", "ratio", "dec_exact_per_read", "dec_formula_delta"])
    grid = np.linspace(0.0005, 0.9995, 1999)
    ms = [g for g in scen.matrices("random") if g["T"] == 2][:n_genes]
    for g in ms:
        unit = g["id"]
        if unit in tab.done:
            continue
        rng = np.random.default_rng(seed)
        TH = np.stack([grid, 1 - grid])  # 2 x G
        PS, PL = g["A_S"] @ TH, g["A_L"] @ TH
        lPS, lPL = np.log(np.maximum(PS, 1e-300)), np.log(np.maximum(PL, 1e-300))
        Q = F.tangent_basis(2)
        IS = np.array([F.fisher_one_read(g["A_S"], np.array([t, 1 - t]), Q)[0, 0] for t in grid])
        IL = np.array([F.fisher_one_read(g["A_L"], np.array([t, 1 - t]), Q)[0, 0] for t in grid])
        res = {}
        rows = []
        for nS in nS_list:
            for nL in nL_list:
                idx = rng.integers(0, len(grid), R)
                cS = np.stack([rng.multinomial(nS, PS[:, i]) for i in idx])
                cL = np.stack([rng.multinomial(nL, PL[:, i]) for i in idx]) if nL else np.zeros((R, PL.shape[0]), int)
                ll = cS @ lPS + (cL @ lPL if nL else 0.0)
                ll -= ll.max(1, keepdims=True)
                w = np.exp(ll)
                w /= w.sum(1, keepdims=True)
                m1 = w @ grid
                v = w @ grid ** 2 - m1 ** 2
                ex = 2 * v  # squared error in theta = 2 * var(theta_1)
                f = float(np.mean(1.0 / (nS * IS + nL * IL)[idx]))
                res[(nS, nL)] = (float(ex.mean()), float(ex.std(ddof=1) / np.sqrt(R)), f)
        for (nS, nL), (e, se, f) in res.items():
            nxt = res.get((nS, nL + 0))
            rows.append(dict(gene=unit, nS=nS, nL=nL, exact=e, se=se, formula=f, ratio=e / f))
        tab.add(unit, rows)
    return tab.read()


if __name__ == "__main__":
    ex = run_exact_T2()
    print(ex.groupby(['nS','nL']).ratio.describe()[['count','mean','min','max']])
    df = run()
    print(len(df))
    print("FD identity worst rel err", df.fd_rel_err.max())
    print("sandwich fails", (df.sandwich_ok == 0).sum())
    e = df.exact_over_delta
    print("exact/delta: min %.4f max %.4f" % (e.min(), e.max()))
    print(df.groupby("nS").exact_over_delta.describe())
    print(df.tail_slope.describe())
