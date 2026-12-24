"""S3.6 pair rules, S3.7a/b, S3.8a/b: pairs of genes and toy genes."""
from __future__ import annotations

import numpy as np

from lib import classes, fisher as F, scen
from lib.tmodel import TheoryGene, phi_tangent_infos
from s3_klink import cA_of


def gene_stats(tg, theta, Wk="identity"):
    phi = tg.phi(theta)
    IS, IL, pS, pL = phi_tangent_infos(tg, phi)
    U = tg.Q
    W = np.eye(tg.T - 1) if Wk == "identity" else U.T @ (U / (phi ** 2)[:, None])
    s = np.linalg.svd(tg.A, compute_uv=False)
    full = s[-1] > 1e-10 * s[0]
    cA = cA_of(s, tg.A.shape[0], tg.T) if full else np.nan
    if not (full and np.isfinite(cA)):
        return None
    keep = tg.A.sum(1) > 0
    pmin, pmax = pS[keep].min(), pS[keep].max()
    lW = np.linalg.eigvalsh(W)[[0, -1]]
    lL = np.linalg.eigvalsh(IL)[[0, -1]]
    K = s[0] / s[-1]
    Lc = lW[0] * lL[0] * pmin ** 2 / (cA ** 4 * s[0] ** 4)
    Uc = (tg.T - 1) * lW[1] * lL[1] * pmax ** 2 / s[0] ** 4
    return dict(K=K, L=Lc, U=Uc, IS=IS, IL=IL, W=W, T=tg.T)


def delta0(st, n):
    Ji = np.linalg.inv(n * st["IS"])
    return float(np.trace(st["W"] @ Ji @ st["IL"] @ Ji))


def run_pairs(n_pairs=60000, seed=31, max_genes=150):
    rng = np.random.default_rng(seed)
    stats = []
    for kind in ("random", "real"):
        for gi, g in enumerate(scen.matrices(kind, "single_end")[:max_genes]):
            tg = TheoryGene(g)
            for prof in ("flat", "skewed"):
                th = scen.theta_profile(tg.T, prof, rng)
                st = gene_stats(tg, th)
                if st:
                    st["id"] = g["id"]
                    stats.append(st)
    N = len(stats)
    res = dict(N=N, a_ante=0, a_viol=0, b_ante=0, b_viol=0, c_ante=0, c_viol=0, disagree_equal_depth=0, pairs=0,
               lt=0, rank_disagree_tot=0)
    for _ in range(n_pairs):
        i, j = rng.integers(N, size=2)
        if i == j:
            continue
        s1, s2 = stats[i], stats[j]
        n1, n2 = 10 ** rng.uniform(2, 7, size=2)
        d1, d2 = delta0(s1, n1), delta0(s2, n2)
        res["pairs"] += 1
        if s1["L"] * s1["K"] ** 4 / n1 ** 2 > s2["U"] * s2["K"] ** 4 / n2 ** 2:
            res["a_ante"] += 1
            res["a_viol"] += int(not d1 > d2)
        if s1["K"] > s2["K"] and s1["U"] * s1["K"] ** 4 / n1 ** 2 < s2["L"] * s2["K"] ** 4 / n2 ** 2:
            res["b_ante"] += 1
            res["b_viol"] += int(not d1 < d2)
        n = n1
        d1e, d2e = delta0(s1, n), delta0(s2, n)
        Q = max(s1["U"] / s1["L"], s2["U"] / s2["L"])
        thr = (Q * max(s1["U"], s2["U"]) / min(s1["U"], s2["U"])) ** 0.25
        if s1["K"] / s2["K"] > thr:
            res["c_ante"] += 1
            res["c_viol"] += int(not d1e > d2e)
        res["disagree_equal_depth"] += int((s1["K"] > s2["K"]) != (d1e > d2e))
    return res


def toy_gene(kind, lens, rng_seed=0):
    """2-isoform gene: alt5 = two alternative first exons, alt3 = two alternative last exons around a common middle."""
    xa, xb, mid, e_common = lens
    if kind == "alt5":
        iso = [[(0, xa), (3000, 3000 + mid), (6000, 6000 + e_common)],
               [(1000, 1000 + xb), (3000, 3000 + mid), (6000, 6000 + e_common)]]
    else:
        iso = [[(0, e_common), (3000, 3000 + mid), (6000, 6000 + xa)],
               [(0, e_common), (3000, 3000 + mid), (7000, 7000 + xb)]]
    return iso


def toy_stats(kind, lens, phi_full=0.05, r=50, n_S=1000, lam0=1.0):
    iso = toy_gene(kind, lens)
    A = classes.short_matrix(iso, r=r, paired=False)
    B = classes.long_matrix(iso, phi=phi_full, trunc="uniform")
    g = dict(id=f"{kind}", T=2, lengths=np.array([sum(e - s for s, e in i) for i in iso]), A_S=A, A_L=B)
    tg = TheoryGene(g, r=r)
    th = np.array([0.5, 0.5])
    phi = tg.phi(th)
    IS, IL, pS, pL = phi_tangent_infos(tg, phi)
    s = np.linalg.svd(A, compute_uv=False)
    K = s[0] / s[-1] if s[-1] > 1e-10 * s[0] else np.inf
    J = lam0 + n_S * IS
    d0 = float((1 / J @ IL / J)[0, 0]) if False else float(IL[0, 0] / J[0, 0] ** 2)
    return dict(K=K, delta=d0, b=float(IL[0, 0]), a=float(IS[0, 0]))


def run_toys(n=4000, seed=5):
    rng = np.random.default_rng(seed)
    found, found_eq_b = [], []
    pool5, pool3 = [], []
    for _ in range(n):
        lens = (int(rng.integers(60, 600)), int(rng.integers(60, 600)), int(rng.integers(100, 1200)), int(rng.integers(100, 1000)))
        for kind, pool in (("alt5", pool5), ("alt3", pool3)):
            pool.append((lens, toy_stats(kind, lens)))
    # pairs (alt5 gene, alt3 gene): K1 > K2 but Delta1 < Delta2
    for (l1, s1) in pool5[:600]:
        for (l2, s2) in pool3[:600]:
            if s1["K"] > s2["K"] and s1["delta"] < s2["delta"]:
                found.append((l1, l2, s1, s2))
                if abs(s1["b"] / s2["b"] - 1) < 0.01:
                    found_eq_b.append((l1, l2, s1, s2))
    return pool5, pool3, found, found_eq_b


def run_s38a(n=200000, seed=3):
    rng = np.random.default_rng(seed)
    bad = 0
    for _ in range(n):
        K1, K2 = np.exp(rng.normal(1.5, 1, 2))
        n1, n2 = 10 ** rng.uniform(1, 6, 2)
        w, b, c = rng.uniform(0.1, 3, 3)
        a1, a2 = n1 * c / K1 ** 2, n2 * c / K2 ** 2
        d1, d2 = w * b / a1 ** 2, w * b / a2 ** 2   # R_g(n) = w/(a + b n): first-read value w b / a^2
        agree = (K1 > K2) == (d1 > d2)
        alg = (K1 - K2) * (K1 ** 2 / n1 - K2 ** 2 / n2) > 0
        bad += int(agree != alg)
    return bad, n


if __name__ == "__main__":
    r = run_pairs()
    print(r)
    # S3.7a
    rng = np.random.default_rng(1)
    worst = 0
    for kind in ("random",):
        for g in scen.matrices(kind, "single_end")[:60]:
            tg = TheoryGene(g)
            st = gene_stats(tg, scen.theta_profile(tg.T, "skewed", rng))
            if st:
                worst = max(worst, abs(delta0(st, 1000) / delta0(st, 10000) - 0.01) / 0.01 if False else abs(delta0(st, 1000) / delta0(st, 10000) - 100) / 100)
    print("S3.7a worst rel dev from 100:", worst)
    p5, p3, found, eqb = run_toys()
    print("S3.7b pairs with K1>K2 and Delta1<Delta2:", len(found), "of", 600 * 600, "; with b within 1%:", len(eqb))
    if found:
        print(found[0])
    if eqb:
        print(eqb[0])
    print("S3.8a mismatches", run_s38a())


def run_combo(r=150, mid=1000, ends=(200, 300, 250, 350), phi_full=0.5):
    """S3.4 toy gene 'combo': isoforms AC, AD, BC, BD with a middle exon of 1000 bp, short reads of 150 bp (single-end).
    Exon lengths of A, B, C, D are not given in the statement; ours are an assumption."""
    la, lb, lc, ld = ends
    A_ = (0, la); B_ = (1000, 1000 + lb)
    M = (5000, 5000 + mid)
    C_ = (8000, 8000 + lc); D_ = (9000, 9000 + ld)
    iso = [[A_, M, C_], [A_, M, D_], [B_, M, C_], [B_, M, D_]]
    A = classes.short_matrix(iso, r=r, paired=False)
    B = classes.long_matrix(iso, phi=phi_full, trunc="uniform")
    g = dict(id="combo", T=4, lengths=np.array([sum(e - s for s, e in i) for i in iso]), A_S=A, A_L=B)
    tg = TheoryGene(g, r=r)
    th = np.full(4, 0.25)
    phi = tg.phi(th)
    IS, IL, pS, pL = phi_tangent_infos(tg, phi)
    s = np.linalg.svd(A, compute_uv=False)
    rank = int(np.sum(s > 1e-10 * s[0]))
    Kpos = s[0] / s[rank - 1]
    d = []
    for nS in (1e2, 1e4, 1e6):
        Ji = np.linalg.inv(np.eye(3) + nS * IS)
        d.append(float(np.trace(Ji @ IL @ Ji)))
    return dict(rank=rank, K=Kpos, delta_by_nS=d, flat_ratio=d[2] / d[1])
