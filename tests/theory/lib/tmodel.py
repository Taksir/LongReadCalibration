"""The theory's model (theory/statements.md, S1) built independently from annotation.

theta  : molecule usage on the simplex.
phi    : nucleotide (start-site) fraction, phi = D theta / (ltilde' theta), ltilde_t = l_t - L + 1.
p^S    = A phi, p^L = B theta. Short reads are single-end with one read length L (r), start uniform.
Fisher information is built by finite-difference Jacobians of theta -> (p^S, p^L), NOT from the
statement's formula Mj, so S1.4 can be tested against it.
"""
from __future__ import annotations

import numpy as np

from . import fisher as F


def phi_of_theta(theta, lt):
    w = lt * theta
    return w / w.sum()


def compat_rows(A):
    """Merge rows of A with identical support (compatibility classes: set of isoforms containing the read)."""
    sup = (A > 0)
    keys = {}
    for i, row in enumerate(map(tuple, sup)):
        keys.setdefault(row, []).append(i)
    return np.stack([A[idx].sum(0) for idx in keys.values()])


class TheoryGene:
    """A gene in the theory model. g: dict from scen.matrices(kind, 'single_end'): A_S, A_L, lengths, T."""

    def __init__(self, g, r=50, compat=False):
        self.id, self.T = g["id"], g["T"]
        self.A = compat_rows(g["A_S"]) if compat else g["A_S"]
        self.B = g["A_L"]
        self.lt = g["lengths"].astype(float) - r + 1.0
        self.Q = F.tangent_basis(self.T)  # U in the statements

    def phi(self, theta):
        return phi_of_theta(theta, self.lt)

    def pS(self, theta):
        return self.A @ self.phi(theta)

    def pL(self, theta):
        return self.B @ theta

    def jac_theta(self, fun, theta, h=1e-30):
        """Jacobian of fun(theta) wrt tangent coordinates xi (theta = theta0 + U xi) by complex-step
        differentiation: exact to machine precision, no subtraction, independent of the statements' formulas."""
        cols = []
        for j in range(self.T - 1):
            d = self.Q[:, j]
            cols.append(np.imag(fun(theta + 1j * h * d)) / h)
        return np.stack(cols, 1)

    def info(self, fun, theta, h=1e-6):
        p = fun(theta)
        G = self.jac_theta(fun, theta, h)
        keep = p > 0
        return G[keep].T @ (G[keep] / p[keep, None]), G, p

    def IS(self, theta):
        return self.info(self.pS, theta)[0]

    def IL(self, theta):
        return self.info(self.pL, theta)[0]

    def IS_formula(self, theta):
        """Statement S1.3 closed form in phi coordinates, then S1.4 change of coordinates."""
        phi = self.phi(theta)
        AU = self.A @ self.Q
        p = self.A @ phi
        I_phi = AU.T @ (AU / p[:, None])
        D = np.diag(self.lt)
        Mj = self.Q.T @ ((np.eye(self.T) - np.outer(phi, np.ones(self.T))) @ D / (self.lt @ theta)) @ self.Q
        return Mj.T @ I_phi @ Mj, I_phi, Mj

    def IL_formula(self, theta):
        BU = self.B @ self.Q
        p = self.B @ theta
        return BU.T @ (BU / p[:, None])


def theta_of_phi(phi, lt):
    w = phi / lt
    return w / w.sum()


def phi_tangent_infos(tg: "TheoryGene", phi):
    """(I_S, I_L, p_S, p_L) in phi-tangent coordinates (phi = phi0 + U xi), I_L by complex step through theta(phi)."""
    pS = lambda x: tg.A @ x
    pL = lambda x: tg.B @ theta_of_phi(x, tg.lt)
    cols = []
    for fun in (pS, pL):
        J = np.stack([np.imag(fun(phi + 1j * 1e-30 * tg.Q[:, j])) / 1e-30 for j in range(tg.T - 1)], 1)
        p = np.real(fun(phi + 0j))
        keep = p > 0
        cols.append((J[keep].T @ (J[keep] / p[keep, None]), p))
    return cols[0][0], cols[1][0], cols[0][1], cols[1][1]
