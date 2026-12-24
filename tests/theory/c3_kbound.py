"""C3: the two-sided bound that ties K to the Fisher information of short reads.

Conjectured statement: for p = A theta and unit v on the tangent space
  ||A v||^2 / p_max <= v' I_S v <= ||A v||^2 / p_min                              (3a)
and the worst-direction variance of ONE short read lies in
  [ p_min K^2 / sigma_max^2 ,  p_max K^2 / sigma_max^2 ]                          (3b)
with K = sigma_max / sigma_min of A on the simplex directions.
We test (3a) for random v and eigenvectors, and (3b) with three definitions of K:
  K_tan   : singular values of A Q (tangent space)           - the statement as written
  K_full  : singular values of A (miniQuant-like)             - K of the full class matrix
  K_pos   : smallest POSITIVE singular value of A Q            - positive-only (rank-deficient case)
p_min, p_max: min and max of p over classes with p_c > 0.
Settings: default (paired-end, r=100) and single_end (r=50), where A Q can be rank deficient.
"""
from __future__ import annotations

import sys

import numpy as np

from lib import fisher as F, scen
from lib.runner import Table

REL = 1e-9  # numerical slack on algebraic inequalities, fixed in advance


def run(kinds=("random", "real"), settings=("default", "single_end"), name="c3_kbound.tsv", nv=20, max_genes=None):
    tab = Table(name, ["unit", "set", "setting", "gene", "T", "profile", "rank_tan", "smax_tan", "smin_tan", "K_tan", "K_full", "K_pos",
                       "pmin", "pmax", "var_worst", "lo_tan", "hi_tan", "ok3a", "ok3b_tan", "ok3b_full", "ok3b_pos",
                       "ok3b_lo_full", "tight_hi", "tight_lo"])
    for setting in settings:
        for kind in kinds:
            for gi, g in enumerate(scen.matrices(kind, setting)[:max_genes]):
                unit = f"{kind}:{setting}:{g['id']}"
                if unit in tab.done:
                    continue
                rng = np.random.default_rng(2000 + gi)
                rows = []
                A = g["A_S"]
                Q = F.tangent_basis(g["T"])
                for prof in scen.PROFILES:
                    th = scen.theta_profile(g["T"], prof, rng)
                    p = A @ th
                    pos = p > 0
                    pmin, pmax = p[pos].min(), p[pos].max()
                    I = F.fisher_one_read(A, th, Q)
                    AQ = A @ Q
                    smax, smin_pos, K_pos, rank = F.sing_values(A, Q)
                    s = np.linalg.svd(AQ, compute_uv=False)
                    full_rank = rank == g["T"] - 1
                    smin = s[-1]
                    # (3a) random directions + eigenvectors (in tangent coordinates, ||v||=1)
                    ok3a = 1
                    V = np.concatenate([rng.standard_normal((g["T"] - 1, nv)), np.linalg.eigh(I)[1]], axis=1)
                    V /= np.linalg.norm(V, axis=0)
                    q = np.einsum("ij,ik,kj->j", V, I, V)
                    nA = np.linalg.norm(AQ @ V, axis=0) ** 2
                    slack = REL * (nA / pmin) + 1e-14 * np.linalg.eigvalsh(I)[-1]  # absolute floor for roundoff
                    if np.any(q < nA / pmax - slack) or np.any(q > nA / pmin + slack):
                        ok3a = 0
                    # worst-direction variance from the SVD of D^-1/2 A Q (no squaring of small singular values)
                    sv = np.linalg.svd((AQ / np.sqrt(p[:, None]))[pos], compute_uv=False)
                    var_worst = np.inf if sv[-1] <= 1e-10 * sv[0] else 1.0 / sv[-1] ** 2
                    smax_full, _, K_full, _ = F.sing_values(A)
                    s_full = np.linalg.svd(A, compute_uv=False)
                    smin_full = s_full[s_full > 1e-10 * s_full[0]][-1]
                    hi = lambda K, sm: pmax * K ** 2 / sm ** 2
                    lo = lambda K, sm: pmin * K ** 2 / sm ** 2
                    ok = lambda K, sm: int(lo(K, sm) * (1 - REL) <= var_worst <= hi(K, sm) * (1 + REL))
                    ok_hi_only = lambda K, sm: int(var_worst <= hi(K, sm) * (1 + REL))
                    rows.append(dict(set=kind, setting=setting, gene=g["id"], T=g["T"], profile=prof, rank_tan=rank,
                                     smax_tan=smax, smin_tan=smin, K_tan=smax / smin if smin > 1e-12 * smax else np.inf,
                                     K_full=K_full, K_pos=K_pos, pmin=pmin, pmax=pmax, var_worst=var_worst,
                                     lo_tan=lo(smax / smin_pos, smax), hi_tan=hi(smax / smin_pos, smax),
                                     ok3a=ok3a, ok3b_tan=ok(smax / smin, smax) if smin > 1e-12 * smax else 0,
                                     ok3b_full=ok(K_full, smax_full), ok3b_pos=ok(K_pos, smax),
                                     ok3b_lo_full=int(lo(K_full, smax_full) * (1 - REL) <= var_worst),
                                     tight_hi=hi(smax / smin_pos, smax) / var_worst if np.isfinite(var_worst) else np.nan,
                                     tight_lo=lo(smax / smin_pos, smax) / var_worst if np.isfinite(var_worst) else np.nan))
                tab.add(unit, rows)
    return tab.read()


if __name__ == "__main__":
    df = run()
    print(len(df))
    print(df.groupby("setting")[["ok3a", "ok3b_tan", "ok3b_full", "ok3b_pos", "ok3b_lo_full"]].mean())
    print(df.groupby("setting").rank_tan.apply(lambda s: (s == df.loc[s.index, "T"] - 1).mean()))
    print(df.groupby("setting")[["tight_hi", "tight_lo"]].describe().T)
