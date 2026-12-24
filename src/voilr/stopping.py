"""Stopping rules for a fixed-panel targeted long-read run (statements S5.2 to S5.6 in theory/statements.md).

Notation. A panel S has true or estimated shares s_g (sum 1 over S), so a run with N on-target reads gives gene g
n_g = N s_g reads (S5.3). Each gene has a Fisher-form risk curve R_g(n) = sum_i c_i / (1 + n m_i) (design.py), its
derivative value Delta_g(n) = -R_g'(n) = sum_i c_i m_i / (1 + n m_i)^2, and the exact one-read value Delta_1 of S2.1.
The run objective is F_S(N) = R_S(N) + lam N with R_S(N) = sum_g R_g(N s_g) and lam = lambda*c, the price of one
on-target read in units of squared usage error.

Rules (all use only data up to the decision point):
  stop_batch        S5.2(b), S5.4(c): at decision j stop if R^_S(N_j) - R^_S(N_{j+1}) < lam (N_{j+1} - N_j), where R^ is the
                    Fisher form at the estimate after batch j (plug-in, geometric batches of any size).
  stop_derivative   S5.3(a): stop if sum_g s^_g Delta^_g(n_g) < lam. `hybrid=True` uses the exact one-read value Delta_1
                    in genes with max sd/theta > 0.2 at J_n and the derivative elsewhere (S5.6).
  plan_from_pilot   S5.5: solve sum_g s^_g Delta^_g(N s^_g) = lam once, from the pilot estimate, and run to that point.
Oracle: solve the same equation at the true curves and shares (S5.2(a), S5.3(a)).
"""
import numpy as np

from .design import prior_precision, risk_curve
from .info import first_read_value, fisher_long, fisher_short_theta, tangent_basis

SDR_REGIME = 0.2


def gene_curves(A, eff, B, theta, nS, a, U=None):
    """Everything needed to evaluate R, Delta and Delta_1 at any long-read count n: dict with c, m (risk curve),
    J0, GL, p (long-read class matrix in tangent coordinates and class probabilities), theta and U."""
    T = len(theta)
    if U is None:
        U = tangent_basis(T)
    IS = fisher_short_theta(A, theta, eff, U)
    IL, p, GL = fisher_long(B, theta, U)
    J0 = prior_precision(theta, a, U) + max(nS, 1.0) * IS
    J0 = (J0 + J0.T) / 2
    c, m = risk_curve(J0, IL)
    return dict(c=c, m=m, J0=J0, IL=IL, GL=GL, p=p, theta=theta, U=U)


def risk(cv, n):
    return float(np.sum(cv["c"] / (1.0 + n * cv["m"])))


def delta(cv, n):
    """-R'(n), Fisher-form marginal value of one more read."""
    return float(np.sum(cv["c"] * cv["m"] / (1.0 + n * cv["m"]) ** 2))


def delta_hybrid(cv, n, regime=SDR_REGIME):
    """Exact one-read value Delta_1 at J_n when max sd/theta > regime, else the derivative. Returns (value, used_exact)."""
    J = cv["J0"] + n * cv["IL"]
    Ji = np.linalg.inv(J)
    cov = cv["U"] @ Ji @ cv["U"].T
    sdr = float(np.max(np.sqrt(np.maximum(np.diag(cov), 0)) / np.maximum(cv["theta"], 1e-3)))
    if sdr <= regime:
        return delta(cv, n), False
    d1, _ = first_read_value(J, None, cv["theta"], cv["U"], cv["GL"], cv["p"])
    return d1, True


def run_risk(C, M, share, N):
    """R_S(N) = sum_g R_g(N s_g) for packed curves C, M (k x Tmax) and shares s (k)."""
    n = (N * share)[:, None]
    return float(np.sum(C / (1.0 + n * M)))


def run_delta(C, M, share, N):
    """Share-weighted marginal value sum_g s_g Delta_g(N s_g) = -R_S'(N)."""
    n = (N * share)[:, None]
    return float(np.sum(share[:, None] * C * M / (1.0 + n * M) ** 2))


def solve_stop(C, M, share, lam, n_hi=1e9):
    """Smallest N with run_delta(N) <= lam (S5.3(a)); 0 if run_delta(0) <= lam. Bisection on log N."""
    if run_delta(C, M, share, 0.0) <= lam:
        return 0.0
    lo, hi = 0.0, 1.0
    while run_delta(C, M, share, hi) > lam:
        lo, hi = hi, hi * 2.0
        if hi > n_hi:
            return float(n_hi)
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if run_delta(C, M, share, mid) > lam:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def objective(C, M, share, N, lam):
    return run_risk(C, M, share, N) + lam * N


def bound_s55(C, M, share, lam, n_hat, n_star):
    """Second-order regret bounds of S5.5 for a stop planned at n_hat (plug-in value equal to lam there), evaluated at the
    TRUE curves. Returns (b1, b2, eta): b1 = R(min) e^2 / (2 lam Delta(n_hat)), b2 = eta^2/2 R(min), where
    e = |lam - Delta(n_hat)| and eta = max(lam/Delta(n_hat), Delta(n_hat)/lam) - 1."""
    d = run_delta(C, M, share, n_hat)
    rmin = run_risk(C, M, share, min(n_hat, n_star))
    if d <= 0:
        return np.inf, np.inf, np.inf
    e = abs(lam - d)
    eta = max(lam / d, d / lam) - 1.0
    return rmin * e * e / (2.0 * lam * d), 0.5 * eta * eta * rmin, eta
