"""K-value, Fisher information, Fisher-form risk, first-read value and capture index.

Notation follows theory/statements.md. Coordinates: tangent coordinates of the simplex for the
molecule usage theta, so squared error of usage is the squared error of xi and W = I.
"""
import numpy as np


def tangent_basis(T):
    """Orthonormal basis U (T x (T-1)) of {v : 1^T v = 0}."""
    M = np.eye(T) - np.ones((T, T)) / T
    u, _, _ = np.linalg.svd(M)
    return u[:, : T - 1]


def singular_values(A, rel_tol=1e-9):
    """Positive singular values of A (those above rel_tol * sigma_max)."""
    s = np.linalg.svd(A, compute_uv=False)
    return s[s > rel_tol * s[0]]


def kvalue(A, rel_tol=1e-9):
    """miniQuant K-value: sigma_max / smallest positive singular value. Returns (K, rank)."""
    s = singular_values(A, rel_tol)
    return float(s[0] / s[-1]), int(len(s))


def phi_from_theta(theta, eff):
    x = theta * eff
    return x / x.sum()


def fisher_short_theta(A, theta, eff, U):
    """Per-read short-read Fisher information in theta-tangent coordinates (S1.3, S1.4)."""
    Lbar = eff @ theta
    phi = phi_from_theta(theta, eff)
    p = A @ phi
    keep = p > 0
    G = ((A - p[:, None]) * eff[None, :] / Lbar) @ U  # A (I - phi 1^T) D / Lbar, then tangent basis
    G, pk = G[keep], p[keep]
    return G.T @ (G / pk[:, None])


def fisher_long(B, theta, U):
    """Per-read long-read Fisher information in theta-tangent coordinates (S1.3).
    Returns (I_L, p, G) with p the class probabilities and G = B U."""
    p = B @ theta
    G = B @ U
    keep = p > 0
    Gk = G[keep]
    return Gk.T @ (Gk / p[keep, None]), p, G


def fisher_form_risk(J):
    """tr(J^-1) with W = I."""
    return float(np.trace(np.linalg.inv(J)))


def first_read_value(J, B, theta, U, GL=None, p=None):
    """Expected one-read decrement of tr(J^-1) (S2.1), and the derivative form Delta(J).
    Delta_1 = sum_c (g_c^T J^-2 g_c / p_c) / (1 + q_c),  q_c = g_c^T J^-1 g_c / p_c^2."""
    if GL is None:
        p = B @ theta
        GL = B @ U
    keep = p > 0
    G, pk = GL[keep], p[keep]
    Ji = np.linalg.inv(J)
    Z = G @ Ji
    quad1 = np.einsum("ij,ij->i", Z, Z)
    q = np.einsum("ij,ij->i", Z, G) / pk**2
    return float(np.sum(quad1 / pk / (1.0 + q))), float(np.sum(quad1 / pk))


def capture_index(J0, IL, mu, w):
    """Returns (h_g, h_g / w_g) with h_g(mu) = R(0) - R(mu w), R(n) = tr((J0 + n I_L)^-1) (S4.3, S4.7)."""
    r0 = fisher_form_risk(J0)
    rn = fisher_form_risk(J0 + mu * w * IL)
    return (r0 - rn), (r0 - rn) / w
