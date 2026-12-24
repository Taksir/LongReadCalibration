"""Per-gene quantities at a given theta used by all checks."""
from __future__ import annotations

import numpy as np

from . import fisher as F


class GeneQ:
    """Matrices, tangent basis, per-read Fisher information at theta, and risk helpers."""

    def __init__(self, g, theta, lam0=0.0, W_kind="identity"):
        self.g, self.theta = g, np.asarray(theta, float)
        self.A_S, self.A_L, self.T = g["A_S"], g["A_L"], g["T"]
        self.Q = F.tangent_basis(self.T)
        self.IS = F.fisher_one_read(self.A_S, self.theta, self.Q)
        self.IL = F.fisher_one_read(self.A_L, self.theta, self.Q)
        self.Lam0 = lam0 * np.eye(self.T - 1)
        self.W = F.W_matrix(self.theta, self.Q, W_kind)

    def J(self, nS, nL):
        return self.Lam0 + nS * self.IS + nL * self.IL

    def R(self, nS, nL):
        return F.risk(self.J(nS, nL), self.W)

    def delta(self, nS, nL):
        return F.value_derivative(self.J(nS, nL), self.IL, self.W)
