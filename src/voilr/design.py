"""Design quantities of one gene for panel choice: Fisher-form risk curve, first-read value, K.

Fisher-form risk after n long reads (W = I): R(n) = tr((J0 + n I_L)^-1), with J0 = Lambda0 + n_S I_S the current
precision. With J0 = L L^T and M = L^-1 I_L L^-T = Q diag(m) Q^T this equals sum_i c_i / (1 + n m_i), with
c_i = |L^-T q_i|^2 (statement S2.2). So the whole curve of a gene is stored as the pair (c, m), and any policy
can evaluate R_g(n) for any n at the cost of one vector operation.

Prior. The estimator (estimate.py) uses a symmetric Dirichlet prior with alpha_t = 1 + a. Its negative log Hessian in
the tangent coordinates at theta is a * U^T diag(theta^-2) U; this is the prior precision used here, so the design
and the estimator share one prior (the knob `a` of the simulation config). It replaces the isotropic precision 1 of
the genome-wide rankings, which has no counterpart in the estimator.
"""
import numpy as np

from .info import first_read_value, fisher_long, fisher_short_theta, kvalue, tangent_basis
from .matrices import short_region_matrix

# Numerical floor on the usage in the prior curvature a / theta_t^2 (and in the sd/theta ratio of the Fisher regime).
# It only keeps the curvature finite when an estimated usage is zero; it does not change theta itself. It is not the
# smoothing of the true usage in sim/build_universe.py, which adds THETA_FLOOR to each isoform and renormalises.
THETA_FLOOR = 1e-3


def combine_long(Bf, Bt, ff):
    """Long-read class matrix for full-length share ff. Isoforms without truncated start positions (Bt column
    empty) give all their mass to the full-length component, as in pipeline._combine."""
    Bt = Bt.copy()
    for t in range(Bt.shape[1]):
        if Bt[:, t].sum() == 0:
            Bt[:, t] = Bf[:, t]
    return ff * Bf + (1 - ff) * Bt


def prior_precision(theta, a, U=None):
    """Hessian of -(a) sum log theta_t in tangent coordinates: a U^T diag(1/theta^2) U."""
    if U is None:
        U = tangent_basis(len(theta))
    th = np.maximum(theta, THETA_FLOOR)
    return a * (U.T * (1.0 / th**2)) @ U


def risk_curve(J0, IL):
    """(c, m) with R(n) = sum_i c_i / (1 + n m_i) = tr((J0 + n IL)^-1)."""
    Lc = np.linalg.cholesky(J0)
    Li = np.linalg.inv(Lc)               # L^-1
    M = Li @ IL @ Li.T
    M = (M + M.T) / 2
    m, Q = np.linalg.eigh(M)
    m = np.maximum(m, 0.0)
    V = Li.T @ Q                          # columns v_i = L^-T q_i
    c = (V * V).sum(0)
    return c, m


def gene_design(A, eff, B, theta, nS, a, U=None, prior_theta=None):
    """Design quantities of one gene at usage `theta` and short-read depth `nS`.

    `prior_theta`: usage at which the prior curvature is evaluated (default: theta itself).

    Returns dict with R0 (current Fisher-form risk), c and m (risk curve), delta1 (exact one-read value, S2.1),
    IL (per-read long Fisher information), sdr (max sd/theta, regime indicator of the numerical checks)."""
    T = len(theta)
    if U is None:
        U = tangent_basis(T)
    IS = fisher_short_theta(A, theta, eff, U)
    IL, p, GL = fisher_long(B, theta, U)
    J0 = prior_precision(theta if prior_theta is None else prior_theta, a, U) + nS * IS
    J0 = (J0 + J0.T) / 2
    c, m = risk_curve(J0, IL)
    d1, dD = first_read_value(J0, B, theta, U, GL, p)
    Ji = np.linalg.inv(J0)
    cov = U @ Ji @ U.T
    sdr = float(np.max(np.sqrt(np.maximum(np.diag(cov), 0)) / np.maximum(theta, THETA_FLOOR)))
    return dict(R0=float(c.sum()), c=c, m=m, delta1=d1, deltaD=dD, sdr=sdr)


def code_free_K(isos, L=150):
    """K of our Note-2 region matrix (fallback when miniQuant-code K is not available)."""
    A, eff, _ = short_region_matrix(isos, L)
    return kvalue(A)[0]
