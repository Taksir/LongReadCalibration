"""S3: K-value link. Coordinates: phi-tangent (statements.md, section S3). Class matrix A = single-end regions-like
classes (r = 50, our own construction); W = I and W = relative-error weight diag(1/phi^2) in phi coordinates."""
from __future__ import annotations

import numpy as np

from lib import fisher as F, scen
from lib.runner import Table
from lib.tmodel import TheoryGene, phi_tangent_infos, phi_of_theta

TOL = 1e-9


def quantities(tg, theta, Wk="identity"):
    phi = tg.phi(theta)
    IS, IL, pS, pL = phi_tangent_infos(tg, phi)
    U = tg.Q
    W = np.eye(tg.T - 1) if Wk == "identity" else U.T @ (U / (phi ** 2)[:, None])
    A = tg.A
    Sc, T = A.shape
    s = np.linalg.svd(A, compute_uv=False)
    keep = (A.sum(1) > 0)
    p = pS[keep]
    return dict(phi=phi, IS=IS, IL=IL, W=W, s=s, S=Sc, T=T, pmin=p.min(), pmax=p.max(), G=U.T @ A.T @ A @ U,
                rs=A.sum(1))


def cA_of(s, S, T):
    sT = s[-1]
    if sT ** 2 * S >= T:
        return np.nan
    return (1 + s[0] * np.sqrt(S / T)) / np.sqrt(1 - sT ** 2 * S / T)


def run(name="s3_klink.tsv", max_genes=None):
    cols = ["unit", "set", "gene", "T", "S", "profile", "W", "full_rank", "cond_ok", "K", "s30_ok", "s31a_ok", "s31b_ok",
            "s32_ok", "s32b_ok", "s33_hi_ok", "s33_lo_ok", "s33_lo_plan_ok", "s35_ok_noprior", "s35_lo_slack", "s35_hi_slack",
            "s35_prior_hi_ok", "s35_prior_lo_ok", "Qslack", "s34_applicable", "s34_lam_ok", "s34_delta_ok", "s34_flat"]
    tab = Table(name, cols)
    for kind in ("random", "real"):
        for gi, g in enumerate(scen.matrices(kind, "single_end")[:max_genes]):
            unit = f"{kind}:{g['id']}"
            if unit in tab.done:
                continue
            tg = TheoryGene(g)
            rng = np.random.default_rng(10000 + gi)
            rows = []
            for prof in scen.PROFILES:
                th = scen.theta_profile(tg.T, prof, rng)
                for Wk in ("identity", "relative"):
                    q = quantities(tg, th, Wk)
                    s, T, S = q["s"], tg.T, q["S"]
                    full = int(s[-1] > 1e-10 * s[0])
                    d = T - 1
                    cA = cA_of(s, S, T) if full else np.nan
                    cond_ok = int(full and np.isfinite(cA))
                    # S3.0
                    phi = q["phi"]
                    s30 = int(phi.min() * q["rs"][q["rs"] > 0].min() * (1 - TOL) <= q["pmin"] and q["pmax"] <= phi.max() * q["rs"].max() * (1 + TOL))
                    row = dict(set=kind, gene=g["id"], T=T, S=S, profile=prof, W=Wk, full_rank=full, cond_ok=cond_ok,
                               K=s[0] / s[-1] if full else np.inf, s30_ok=s30)
                    IS, IL, W, G = q["IS"], q["IL"], q["W"], q["G"]
                    # S3.1 (a): Loewner
                    ea = np.linalg.eigvalsh(IS - G / q["pmax"]).min()
                    eb = np.linalg.eigvalsh(G / q["pmin"] - IS).min()
                    scale = np.linalg.eigvalsh(G / q["pmin"]).max()
                    row["s31a_ok"] = int(ea >= -TOL * scale and eb >= -TOL * scale)
                    if full:
                        lhs = q["pmin"] * np.trace(W @ np.linalg.inv(G))
                        mid = np.trace(W @ np.linalg.inv(IS))
                        rhs = q["pmax"] * np.trace(W @ np.linalg.inv(G))
                        row["s31b_ok"] = int(lhs * (1 - 1e-7) <= mid <= rhs * (1 + 1e-7))
                    if cond_ok:
                        smin_AU = np.linalg.svd(tg.A @ tg.Q, compute_uv=False)[-1]
                        row["s32_ok"] = int(s[-1] * (1 - TOL) <= smin_AU <= min(s[-2], cA * s[-1]) * (1 + TOL))
                        row["s32b_ok"] = int(s[0] <= np.sqrt(q["rs"].max()) * (1 + TOL))
                        K = s[0] / s[-1]
                        lam_max = np.linalg.eigvalsh(np.linalg.inv(IS))[-1]  # per one short read (n_S = 1)
                        hi = q["pmax"] * K ** 2 / s[0] ** 2
                        lo = q["pmin"] / cA ** 2 * K ** 2 / s[0] ** 2
                        lo_plan = q["pmin"] * K ** 2 / s[0] ** 2
                        row["s33_hi_ok"] = int(lam_max <= hi * (1 + 1e-7))
                        row["s33_lo_ok"] = int(lam_max >= lo * (1 - 1e-7))
                        row["s33_lo_plan_ok"] = int(lam_max >= lo_plan * (1 - 1e-7))
                        # S3.5, J = n_S I_S, no prior
                        lWmin, lWmax = np.linalg.eigvalsh(W)[[0, -1]]
                        lLmin, lLmax = np.linalg.eigvalsh(IL)[[0, -1]]
                        Lc = lWmin * lLmin * q["pmin"] ** 2 / (cA ** 4 * s[0] ** 4)
                        Uc = (T - 1) * lWmax * lLmax * q["pmax"] ** 2 / s[0] ** 4
                        ok, lo_s, hi_s = 1, np.inf, np.inf
                        for nS in (10, 1000, 100000):
                            Ji = np.linalg.inv(nS * IS)
                            D0 = np.trace(W @ Ji @ IL @ Ji)
                            lo_s = min(lo_s, D0 / (Lc * K ** 4 / nS ** 2)) if Lc > 0 else lo_s
                            hi_s = min(hi_s, Uc * K ** 4 / nS ** 2 / D0)
                            if not (Lc * K ** 4 / nS ** 2 * (1 - 1e-7) <= D0 <= Uc * K ** 4 / nS ** 2 * (1 + 1e-7)):
                                ok = 0
                            # with prior: upper holds; lower is lmin(W) lmin(IL) / (lmax(Lam0) + nS lmin(IS))^2
                        row.update(s35_ok_noprior=ok, s35_lo_slack=lo_s, s35_hi_slack=hi_s, Qslack=Uc / Lc if Lc > 0 else np.inf)
                        hp, lp = 1, 1
                        lam0 = 1.0
                        for nS in (10, 1000, 100000):
                            Ji = np.linalg.inv(lam0 * np.eye(d) + nS * IS)
                            D0 = np.trace(W @ Ji @ IL @ Ji)
                            if D0 > Uc * K ** 4 / nS ** 2 * (1 + 1e-7):
                                hp = 0
                            lowp = lWmin * lLmin / (lam0 + nS * np.linalg.eigvalsh(IS)[-1]) ** 2  # lmax(Lam0)+nS*lmin(IS) read literally below
                            lowp2 = lWmin * lLmin / (lam0 + nS * np.linalg.eigvalsh(IS)[0]) ** 2
                            if D0 < lowp2 * (1 - 1e-7):
                                lp = 0
                        row.update(s35_prior_hi_ok=hp, s35_prior_lo_ok=lp)
                    # S3.4 rank deficient
                    if not full:
                        U_, s_, Vt = np.linalg.svd(tg.A @ tg.Q)
                        r = int(np.sum(s_ > 1e-10 * s_[0]))
                        ker = Vt[r:].T  # kernel of A U, in tangent coords
                        lam0 = 1.0
                        okl, okd = 1, 1
                        deltas = []
                        for nS in (10, 1000, 100000):
                            J = lam0 * np.eye(d) + nS * IS
                            # kernel directions carry no short-read information: ||I_S v|| <= 1e-9 ||I_S||, and then
                            # lambda_max(J^-1) = 1/lambda0 follows; the eigenvalue itself is roundoff-limited (nS * eps * ||I_S||)
                            if np.linalg.norm(IS @ ker, axis=0).max() > 1e-9 * np.linalg.norm(IS, 2) or \
                                    abs(np.linalg.eigvalsh(np.linalg.inv(J))[-1] - 1 / lam0) > max(1e-6, 100 * nS * 1.1e-16 * np.linalg.norm(IS, 2)):
                                okl = 0
                            Ji = np.linalg.inv(J)
                            D0 = np.trace(W @ Ji @ IL @ Ji)
                            deltas.append(D0)
                            lWmin = np.linalg.eigvalsh(W)[0]
                            for j in range(ker.shape[1]):
                                v = ker[:, j]
                                if D0 < lWmin * (v @ IL @ v) / lam0 ** 2 * (1 - 1e-7):
                                    okd = 0
                        row.update(s34_applicable=1, s34_lam_ok=okl, s34_delta_ok=okd,
                                   s34_flat=deltas[-1] / deltas[0])
                    rows.append(row)
            tab.add(unit, rows)
    return tab.read()


if __name__ == "__main__":
    df = run()
    print(len(df), "rows; full rank", df.full_rank.mean(), "cond ok", df.cond_ok.mean())
    for c in ["s30_ok", "s31a_ok", "s31b_ok", "s32_ok", "s32b_ok", "s33_hi_ok", "s33_lo_ok", "s33_lo_plan_ok", "s35_ok_noprior",
              "s35_prior_hi_ok", "s35_prior_lo_ok", "s34_lam_ok", "s34_delta_ok"]:
        x = df[c].dropna()
        print(c, len(x), "frac ok", x.mean())
    print("S3.5 Qslack", df.Qslack.replace(np.inf, np.nan).describe())
    print("S3.4 flat ratio Delta(1e5)/Delta(10)", df.s34_flat.describe())


def plan_lower_search(n=200000, seed=123):
    """Conjectured statement (3b), lower side: worst-direction variance >= p_min K^2 / sigma_1^2 (no c_A factor).
    Random column-stochastic A (S x T, T = 2..4), interior phi. Returns (violations, tried, worst ratio, instance)."""
    rng = np.random.default_rng(seed)
    cnt, tried, worst, inst = 0, 0, np.inf, None
    for _ in range(n):
        T = int(rng.integers(2, 5))
        S = int(rng.integers(T, T + 4))
        A = rng.dirichlet(np.ones(S) * rng.uniform(0.3, 3), size=T).T
        phi = rng.dirichlet(np.ones(T) * 2)
        p = A @ phi
        if p.min() <= 1e-12:
            continue
        U = F.tangent_basis(T)
        Gm = A @ U / np.sqrt(p[:, None])
        I = Gm.T @ Gm
        s = np.linalg.svd(A, compute_uv=False)
        if s[-1] < 1e-8 * s[0]:
            continue
        K = s[0] / s[-1]
        lam = np.linalg.eigvalsh(np.linalg.inv(I))[-1]
        r = lam / (p.min() * K ** 2 / s[0] ** 2)
        tried += 1
        cnt += int(r < 1)
        if r < worst:
            worst, inst = r, (A, phi)
    return cnt, tried, worst, inst
