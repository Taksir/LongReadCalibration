"""Batched EM (MLE or Dirichlet-MAP) for the joint short + long read multinomial model."""
from __future__ import annotations

import numpy as np


def em_batch(A_S, A_L, nS_counts, nL_counts, alpha=None, iters=3000, tol=1e-10, theta0=None):
    """Fit theta for R replicates. nS_counts: R x C_S, nL_counts: R x C_L (integers).
    alpha: Dirichlet parameters (T,), MAP if given (needs alpha_t >= 1), MLE otherwise.
    Returns theta (R x T) and number of iterations used."""
    T = A_S.shape[1]
    R = nS_counts.shape[0]
    A = np.vstack([A_S, A_L]) if A_L is not None and A_L.shape[0] else A_S
    n = np.hstack([nS_counts, nL_counts]) if A_L is not None and A_L.shape[0] else nS_counts
    N = n.sum(1, keepdims=True)
    pc = (alpha - 1.0) if alpha is not None else np.zeros(T)
    theta = np.full((R, T), 1.0 / T) if theta0 is None else theta0.copy()
    for it in range(iters):
        p = theta @ A.T
        p = np.maximum(p, 1e-300)
        upd = theta * ((n / p) @ A)
        new = (upd + pc) / (N + pc.sum())
        d = np.max(np.abs(new - theta))
        theta = new
        if d < tol:
            break
    return theta, it + 1


def mc_mse(A_S, A_L, theta, nS, nL, R, rng, alpha=None, W=None, **kw):
    """Monte Carlo mean of (theta_hat - theta)' W (theta_hat - theta) with its standard error."""
    T = len(theta)
    pS = A_S @ theta
    cS = rng.multinomial(nS, pS / pS.sum(), size=R) if nS > 0 else np.zeros((R, A_S.shape[0]), int)
    if nL > 0:
        pL = A_L @ theta
        cL = rng.multinomial(nL, pL / pL.sum(), size=R)
    else:
        cL = np.zeros((R, A_L.shape[0]), int)
    th, it = em_batch(A_S, A_L, cS, cL, alpha=alpha, **kw)
    err = th - theta
    if W is None:
        W = np.eye(T)
    e2 = np.einsum("ri,ij,rj->r", err, W, err)
    return float(e2.mean()), float(e2.std(ddof=1) / np.sqrt(R)), th, it
