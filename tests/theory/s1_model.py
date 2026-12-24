"""S1: model statements (tests written from the statement table in theory/statements.md)."""
from __future__ import annotations

import numpy as np

from lib import fisher as F, scen
from lib.runner import Table
from lib.tmodel import TheoryGene, compat_rows


def theta_for(T, kind, rng):
    return scen.theta_profile(T, kind, rng)


def run(name="s1_model.tsv", max_genes=None):
    tab = Table(name, ["unit", "set", "gene", "T", "profile", "compat", "colsum_A", "colsum_B", "ker_in_1perp",
                       "rank_A_eq_T", "ident_S_match", "J_pd_rank_cond", "J_pd_eig", "s13_score", "s13_obs_hess",
                       "s14_info", "s14_Mj_fd", "s14_lt_equal", "s15_info_change", "s15_K_before", "s15_K_after",
                       "rank_A", "rank_stack"])
    for kind in ("random", "real"):
        base = scen.matrices(kind, "single_end")[:max_genes]
        for gi, g in enumerate(base):
            unit = f"{kind}:{g['id']}"
            if unit in tab.done:
                continue
            rng = np.random.default_rng(3000 + gi)
            rows = []
            for compat in (False, True):
                tg = TheoryGene(g, compat=compat)
                T = tg.T
                Q = tg.Q
                rA = np.linalg.matrix_rank(tg.A, tol=1e-10 * np.linalg.norm(tg.A, 2))
                for prof in scen.PROFILES:
                    th = theta_for(T, prof, rng)
                    # S1.1
                    cs_A = np.abs(tg.A.sum(0) - 1).max()
                    cs_B = np.abs(tg.B.sum(0) - 1).max()
                    # S1.2a: every null vector of A has 1'v = 0
                    U_, s, Vt = np.linalg.svd(tg.A)
                    nullv = Vt[np.sum(s > 1e-10 * s[0]):]
                    ker_ok = float(np.abs(nullv.sum(1)).max()) if len(nullv) else 0.0
                    # S1.2b: rank A = T  <=>  lambda_min(I_S^phi) > 0 (via SVD of D^-1/2 A Q in phi coordinates)
                    phi = tg.phi(th)
                    pS = tg.A @ phi
                    sv = np.linalg.svd((tg.A @ Q) / np.sqrt(pS[:, None]), compute_uv=False)
                    ident = int(sv[-1] > 1e-10 * sv[0])
                    # S1.2c: J PD iff ker(A U Mj) ∩ ker(B U) = {0}; test both sides independently
                    I_S, I_phi, Mj = tg.IS_formula(th)
                    stack = np.vstack([tg.A @ Q @ Mj, tg.B @ Q])
                    sst = np.linalg.svd(stack, compute_uv=False)
                    cond_rank = int(sst[-1] > 1e-10 * sst[0])  # injective <=> trivial intersection
                    IL = tg.IL(th)
                    # PD from per-read information built by finite differences (independent of Mj)
                    Jfd = tg.IS(th) + IL
                    pd_eig = int(np.linalg.eigvalsh(Jfd)[0] > 1e-10 * np.linalg.eigvalsh(Jfd)[-1])
                    # S1.3: formula vs score covariance (FD) and observed info vs FD Hessian of -log p_c
                    I_fd, G, p = tg.info(tg.pL, th)
                    I_cl = tg.IL_formula(th)
                    s13 = np.abs(I_fd - I_cl).max() / np.abs(I_cl).max()
                    # observed information h_c h_c' vs second difference of -log p_c on a few classes
                    worst_obs = 0.0
                    for c in np.flatnonzero(p > 0)[:5]:
                        h = (tg.B @ Q)[c] / p[c]
                        Hn = np.zeros((T - 1, T - 1))
                        eps = 1e-2 * p[c] / np.linalg.norm((tg.B @ Q)[c])  # keeps the relative change of p_c small
                        for a in range(T - 1):
                            for b in range(T - 1):
                                def lp(sa, sb):
                                    x = th + eps * (sa * Q[:, a] + sb * Q[:, b])
                                    return np.log((tg.B @ x)[c])
                                Hn[a, b] = -(lp(1, 1) - lp(1, -1) - lp(-1, 1) + lp(-1, -1)) / (4 * eps ** 2)
                        worst_obs = max(worst_obs, np.abs(Hn - np.outer(h, h)).max() / np.abs(np.outer(h, h)).max())
                    # S1.4: I_S^theta = Mj' I_phi Mj vs FD information; Mj vs FD Jacobian of phi
                    s14 = np.abs(tg.IS(th) - I_S).max() / np.abs(I_S).max()
                    Jphi = tg.jac_theta(tg.phi, th)           # dphi/dxi (T x T-1)
                    Mj_fd = Q.T @ Jphi
                    s14b = np.abs(Mj_fd - Mj).max() / np.abs(Mj).max()
                    # S1.4 equal lengths: Mj = I
                    tg2 = TheoryGene(g)
                    tg2.lt = np.full(T, 200.0)
                    _, _, Mj2 = tg2.IS_formula(th)
                    s14c = np.abs(Mj2 - np.eye(T - 1)).max()
                    # S1.5: split classes into proportional rows; info unchanged, K changes
                    Asplit = []
                    for row in tg.A:
                        k = int(rng.integers(1, 4))
                        a = rng.dirichlet(np.ones(k))
                        for aj in a:
                            Asplit.append(aj * row)
                    Asplit = np.array(Asplit)
                    tg3 = TheoryGene(g)
                    tg3.A = Asplit
                    I_split = tg3.IS(th)
                    s15 = np.abs(I_split - tg.IS(th)).max() / max(np.abs(tg.IS(th)).max(), 1e-300)
                    K0 = F.sing_values(tg.A)[2]
                    K1 = F.sing_values(Asplit)[2]
                    rows.append(dict(set=kind, gene=g["id"], T=T, profile=prof, compat=int(compat), colsum_A=cs_A,
                                     colsum_B=cs_B, ker_in_1perp=ker_ok, rank_A_eq_T=int(rA == T), ident_S_match=int(ident == int(rA == T)),
                                     J_pd_rank_cond=cond_rank, J_pd_eig=pd_eig, s13_score=s13, s13_obs_hess=worst_obs,
                                     s14_info=s14, s14_Mj_fd=s14b, s14_lt_equal=s14c, s15_info_change=s15,
                                     s15_K_before=K0, s15_K_after=K1, rank_A=rA, rank_stack=int(np.sum(sst > 1e-10 * sst[0]))))
            tab.add(unit, rows)
    return tab.read()


if __name__ == "__main__":
    df = run()
    pd = __import__("pandas")
    print(len(df))
    for c in ["colsum_A", "colsum_B", "ker_in_1perp", "s13_score", "s13_obs_hess", "s14_info", "s14_Mj_fd", "s14_lt_equal", "s15_info_change"]:
        print(c, "max", df[c].max())
    print("rank A = T fraction", df.rank_A_eq_T.mean(), " S1.2b match", df.ident_S_match.mean())
    print("S1.2c agree", (df.J_pd_rank_cond == df.J_pd_eig).mean(), "J PD frac", df.J_pd_eig.mean())
    print("K changes under split", (np.abs(df.s15_K_after - df.s15_K_before) > 1e-9 * df.s15_K_before).mean())


def run_s12c_synthetic(n=3000, seed=17):
    """S1.2c on synthetic class matrices where both A and B can be rank deficient (so J can be singular):
    J PD (eigenvalue test on finite-difference information) <=> stack [A U Mj; B U] has full column rank."""
    rng = np.random.default_rng(seed)
    agree = nonpd = 0
    for _ in range(n):
        T = int(rng.integers(3, 7))
        def rank_def_matrix(deficient):
            S = int(rng.integers(T, T + 4))
            M = rng.dirichlet(np.ones(S) * 0.7, size=T).T
            if deficient:
                k = int(rng.integers(1, 3))
                for j in range(T - k, T):    # column = convex combination of earlier columns -> rank deficiency
                    w = rng.dirichlet(np.ones(j))
                    M[:, j] = M[:, :j] @ w
            return M
        A = rank_def_matrix(rng.random() < 0.6)
        B = rank_def_matrix(rng.random() < 0.6)
        tg = TheoryGene.__new__(TheoryGene)
        tg.id, tg.T, tg.A, tg.B = "syn", T, A, B
        tg.lt = rng.uniform(100, 3000, T)
        tg.Q = F.tangent_basis(T)
        th = rng.dirichlet(np.ones(T) * 2)
        I_S, I_phi, Mj = tg.IS_formula(th)
        stack = np.vstack([A @ tg.Q @ Mj, B @ tg.Q])
        sst = np.linalg.svd(stack, compute_uv=False)
        cond = sst[-1] > 1e-9 * sst[0]
        J = tg.IS(th) + tg.IL(th)
        ev = np.linalg.eigvalsh(J)
        pd_ = ev[0] > 1e-9 * ev[-1]
        agree += int(cond == pd_)
        nonpd += int(not pd_)
    return dict(agree=agree, n=n, non_pd_cases=nonpd)
