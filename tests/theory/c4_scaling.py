"""C4: the conjectured 'K^4 over depth squared' scaling and rank agreement between K and the value of a first long read.

Delta(0) = tr(W J_S^-1 I_L J_S^-1), J_S = Lam0 + n_S I_S, Lam0 = I, W = I, default class model (paired-end r = 100).
(a) slope of log Delta(0) vs log n_S (conjectured: -2).
(b) cross-gene slope of log Delta(0) vs log K at fixed depth (conjectured: +4) and Spearman correlation.
(c) Kendall tau between the K ranking and the Delta(0) ranking when depth varies across genes as exp(sigma z).
"""
from __future__ import annotations

import numpy as np
from scipy.stats import kendalltau, spearmanr

from lib import fisher as F, scen
from lib.quantities import GeneQ


def run(seed=21, max_genes=None):
    rng = np.random.default_rng(seed)
    rows = []
    for kind in ("random", "real"):
        for g in scen.matrices(kind, "default")[:max_genes]:
            th = scen.theta_profile(g["T"], "skewed", rng)
            q = GeneQ(g, th, lam0=1.0)
            Q = q.Q
            smax, smin_pos, K, rank = F.sing_values(g["A_S"], Q)
            full = rank == g["T"] - 1
            d = [q.delta(n, 0.0) for n in (1e4, 1e5, 1e6)]
            slope = np.log(d[2] / d[1]) / np.log(10)
            rows.append(dict(set=kind, gene=g["id"], T=g["T"], K=K, full=int(full), slope_1e5_1e6=slope,
                             d1e4=d[0], lam_min_IS=float(np.linalg.eigvalsh(q.IS)[0])))
    import pandas as pd
    df = pd.DataFrame(rows)
    return df


if __name__ == "__main__":
    df = run()
    f = df[df.full == 1]
    print("genes", len(df), "full rank", len(f))
    print("slope vs n_S (1e5->1e6):", f.slope_1e5_1e6.describe())
    ok = f[(f.lam_min_IS > 1e-8) & np.isfinite(f.K) & (f.d1e4 > 0)]
    X = np.log(ok.K.values)
    Y = np.log(ok.d1e4.values)
    b = np.polyfit(X, Y, 1)
    print("cross-gene slope log Delta vs log K (n_S=1e4):", b[0], " Spearman", spearmanr(ok.K, ok.d1e4)[0])
    for T in (2, 3, 5, 8):
        s = ok[ok["T"] == T]
        if len(s) > 10 and s.K.nunique() > 2:
            print("  T =", T, "n", len(s), "slope", np.polyfit(np.log(s.K), np.log(s.d1e4), 1)[0], "spearman", spearmanr(s.K, s.d1e4)[0])
    rng = np.random.default_rng(4)
    for sig in (0.0, 0.5, 1.0, 2.0, 3.0):
        taus = []
        for _ in range(200):
            z = rng.standard_normal(len(ok))
            dep = 1e4 * np.exp(sig * z)
            # Delta scales as 1/depth^2 only in the full-rank, prior-free regime; use the exact scaling for a quick ranking
            val = ok.d1e4.values * (1e4 / dep) ** 2
            taus.append(kendalltau(ok.K.values, val)[0])
        print("  depth sd (log) %.1f: Kendall tau(K, Delta) = %.3f" % (sig, np.mean(taus)))
