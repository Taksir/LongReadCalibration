"""Numerics on the simplex: Fisher information, risk, value of a long read, K-value.

All matrices live in tangent coordinates: Q (T x T-1) is an orthonormal basis of 1-perp,
and theta + Q z, z in R^(T-1), parametrises the simplex locally.
"""
from __future__ import annotations

import numpy as np
from scipy.linalg import null_space


def tangent_basis(T):
    return null_space(np.ones((1, T)))


def class_prob(A, theta):
    return A @ theta


def fisher_one_read(A, theta, Q=None, eps=0.0):
    """Per-read Fisher information I = Q' A' diag(1/p) A Q on the tangent space.

    Rows with p == 0 are dropped (they are never observed at theta).
    """
    if Q is None:
        Q = tangent_basis(A.shape[1])
    p = A @ theta
    keep = p > eps
    G = A[keep] @ Q
    return G.T @ (G / p[keep, None])


def fisher_by_score(A, theta, Q=None, h=1e-3):
    """Independent check of I: E[score score'] with the score from central finite differences
    of log p along tangent directions (no use of the closed form G' diag(1/p) G)."""
    T = A.shape[1]
    if Q is None:
        Q = tangent_basis(T)
    p = A @ theta
    keep = p > 0
    S = np.zeros((keep.sum(), T - 1))
    for j in range(T - 1):
        d = Q[:, j]
        # step so that theta +- h d stays inside the simplex
        # relative step: h is a fraction of the smallest theta_t, so tiny classes stay in the linear regime
        hj = h * np.min(theta / np.maximum(np.abs(d), 1e-300))
        lp = np.log((A @ (theta + hj * d))[keep])
        lm = np.log((A @ (theta - hj * d))[keep])
        S[:, j] = (lp - lm) / (2 * hj)
    pk = p[keep]
    return S.T @ (S * pk[:, None])


def W_matrix(theta, Q, kind="identity"):
    if kind == "identity":
        return Q.T @ Q
    if kind == "relative":
        return Q.T @ (Q / (theta ** 2)[:, None])
    raise ValueError(kind)


def risk(J, W, tol=1e-12):
    """tr(W J^-1); +inf if J is numerically singular."""
    w = np.linalg.eigvalsh(J)
    if w[0] <= tol * max(w[-1], 1e-300):
        return np.inf
    return float(np.trace(W @ np.linalg.inv(J)))


def info_total(nS, nL, IS, IL, Lam0=None):
    J = nS * IS + nL * IL
    if Lam0 is not None:
        J = J + Lam0
    return J


def value_derivative(J, IL, W):
    """Delta = tr(W J^-1 I_L J^-1)  (= -dR/dn_L)."""
    Ji = np.linalg.inv(J)
    return float(np.trace(W @ Ji @ IL @ Ji))


def exact_one_read_decrement(J, IL):
    """R(n) - R(n+1) with J(n+1) = J(n) + I_L (information-additive model), as a function
    returning a closure of W."""
    Ji = np.linalg.inv(J)
    Ji2 = np.linalg.inv(J + IL)
    return lambda W: float(np.trace(W @ (Ji - Ji2)))


def expected_posterior_decrement(J, A_L, theta, Q, W):
    """Expected drop in Laplace posterior risk from ONE actual long read: the read falls in class
    c w.p. p_c and adds the *observed* information a_c a_c' / p_c^2 (rank one, tangent coordinates).
    Returns R(J) - E_c[ R(J + a_c a_c'/p_c^2) ]  (exact enumeration over classes)."""
    p = A_L @ theta
    G = A_L @ Q
    Ji = np.linalg.inv(J)
    R0 = float(np.trace(W @ Ji))
    ex = 0.0
    for c in np.flatnonzero(p > 0):
        g = G[c] / p[c]
        # Sherman-Morrison
        u = Ji @ g
        Jn = Ji - np.outer(u, u) / (1.0 + g @ u)
        ex += p[c] * float(np.trace(W @ Jn))
    return R0 - ex


def sing_values(A, Q=None, rcond=1e-10):
    """(sigma_max, sigma_min_pos, K, rank) of A (full) or A Q (tangent)."""
    M = A if Q is None else A @ Q
    s = np.linalg.svd(M, compute_uv=False)
    pos = s[s > rcond * s[0]]
    return float(s[0]), float(pos[-1]), float(s[0] / pos[-1]), int(len(pos))


def lam_min(I):
    return float(np.linalg.eigvalsh(I)[0])
