"""Exact checks of three theory items (Counterexample S2.8, Proposition S3.8(b), Proposition S4.5b).

  python3 tests/theory/exact_examples.py  ->  results/theory_checks/exact_examples.tsv

1. S2.8 / S2.8b: an exact instance with full-length reads (B = I) where the expected observed-update risk
   f_n = E tr((J0 + S_n)^-1) is not discretely convex at n = 0. Exact rational arithmetic, all read paths.
2. S3.8(b): two genes with equal short-read depth and equal long-read information per read (I_L = 2),
   where the K order and the value order disagree. Class matrices come from voilr.matrices (the paper's code).
3. S4.5b: the reduction from SUBSET SUM for the proportional-allocation panel problem. Exhaustive check on
   small instances with exact fractions.
"""
from __future__ import annotations

import itertools
import os
import sys
from fractions import Fraction as Fr

import numpy as np
import sympy as sp

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
from voilr import info, matrices  # noqa: E402

rows = []


def add(claim, quantity, value):
    rows.append((claim, quantity, value))
    print(claim, "|", quantity, "|", value)


# ------------------------------------------------------------------ 1. S2.8b counterexample (exact)
def s28b():
    r202 = sp.sqrt(202)
    u1 = sp.Matrix([1, -1, 10, -10]) / r202
    u2 = sp.Matrix([1, 1, -1, -1]) / 2
    u3 = sp.Matrix([10, -10, -1, 1]) / r202
    U = sp.Matrix.hstack(u1, u2, u3)
    assert sp.simplify(U.T * U - sp.eye(3)) == sp.zeros(3, 3)
    assert sp.simplify(sp.Matrix([[1, 1, 1, 1]]) * U) == sp.zeros(1, 3)
    p = [sp.Rational(9, 20), sp.Rational(9, 20), sp.Rational(1, 20), sp.Rational(1, 20)]
    J0 = sp.diag(sp.Rational(1, 100), sp.Rational(1, 10), 10)
    H = [U.row(i).T / p[i] for i in range(4)]    # score of a full-length read of isoform i, tangent coordinates

    def risk(J):
        return sp.nsimplify(sp.simplify((J.inv()).trace()))

    f0 = risk(J0)
    f1 = sum(p[i] * risk(J0 + H[i] * H[i].T) for i in range(4))
    f2 = sum(p[i] * p[j] * risk(J0 + H[i] * H[i].T + H[j] * H[j].T) for i in range(4) for j in range(4))
    f0, f1, f2 = (sp.Rational(x) if x.is_Rational else sp.nsimplify(x) for x in (f0, f1, f2))
    d2 = sp.simplify(f0 - 2 * f1 + f2)
    add("S2.8b", "instance", "B = I_4, theta = (9,9,1,1)/20, W = I_3, U = [u1 u2 u3], "
        "u1 = (1,-1,10,-10)/sqrt(202), u2 = (1,1,-1,-1)/2, u3 = (10,-10,-1,1)/sqrt(202), J0 = diag(1/100, 1/10, 10)")
    add("S2.8b", "f0, f1, f2 (exact, shown to 9 decimals)",
        f"{float(f0):.9f}, {float(f1):.9f}, {float(f2):.9f}")
    add("S2.8b", "second difference f0 - 2 f1 + f2 (exact rational: " + ("yes" if d2.is_Rational else "no") + ")",
        f"{float(d2):.9f}")
    # floating-point cross-check by enumeration with numpy
    Un = np.array(U.evalf(30).tolist(), float)
    pn = np.array([9, 9, 1, 1]) / 20
    Hn = Un / pn[:, None]
    J0n = np.diag([0.01, 0.1, 10.0])
    g = [np.trace(np.linalg.inv(J0n))]
    g.append(sum(pn[i] * np.trace(np.linalg.inv(J0n + np.outer(Hn[i], Hn[i]))) for i in range(4)))
    g.append(sum(pn[i] * pn[j] * np.trace(np.linalg.inv(J0n + np.outer(Hn[i], Hn[i]) + np.outer(Hn[j], Hn[j])))
                 for i in range(4) for j in range(4)))
    add("S2.8b", "float64 cross-check of the second difference", f"{g[0] - 2 * g[1] + g[2]:.9f}")
    return float(d2)


# ------------------------------------------------------------------ 2. S3.8(b) equal-information pair
def s38b():
    L, nS = 150, 1000
    genes = {
        "A": [[(0, 749), (1200, 1400)], [(0, 749), (1500, 1700)]],
        "B": [[(0, 474), (600, 1075), (1200, 1400)], [(0, 474), (600, 1075), (1500, 1700)]],
    }
    th = np.array([0.5, 0.5])
    U = info.tangent_basis(2)
    out = {}
    for name, isos in genes.items():
        A, eff, keys = matrices.short_region_matrix(isos, L)
        K, rank = info.kvalue(A)
        IS = info.fisher_short_theta(A, th, eff, U)
        IL, p, G = info.fisher_long(np.eye(2), th, U)          # full-length reads: B = I
        J = nS * IS
        d1, d0 = info.first_read_value(J, np.eye(2), th, U)
        out[name] = dict(K=K, rank=rank, IS=float(IS[0, 0]), IL=float(IL[0, 0]), d0=d0, d1=d1, eff=eff.tolist())
        add("S3.8(b)", f"gene {name}: exons {isos}", f"K = {K:.6f}, rank {rank}, effective lengths {eff.tolist()}, "
            f"I_S = {IS[0, 0]:.6f}, I_L = {IL[0, 0]:.6f}, Delta(0) = {d0:.4e}, Delta_1 = {d1:.4e}")
    a, b = out["A"], out["B"]
    ok = abs(a["IL"] - b["IL"]) < 1e-12 and a["K"] > b["K"] and a["d0"] < b["d0"] and a["d1"] < b["d1"]
    add("S3.8(b)", "equal n_S and I_L; K_A > K_B but Delta_A < Delta_B (derivative and one-read value)",
        "PASS" if ok else "FAIL")
    # 3'-anchored truncated reads that reach the distinct last exon identify the isoform as well: B_trunc = I here
    for name, isos in genes.items():
        Bt = matrices.long_read_matrix(isos, full_frac=0.0)
        Bt = Bt[0] if isinstance(Bt, tuple) else Bt
        add("S3.8(b)", f"gene {name}: truncated-read class matrix (columns = isoforms)", np.array2string(np.asarray(Bt),
            precision=4, separator=","))
    return ok


# ------------------------------------------------------------------ 3. S4.5b reduction from SUBSET SUM
def gain(ws, Rs, S, B=Fr(1)):
    """Proportional allocation: gene i in S gets n_i = B w_i / sum_S w. Gain = sum_S R_i(0) - R_i(n_i)."""
    x = sum(ws[i] for i in S)
    return sum(Rs[i](Fr(0)) - Rs[i](B * ws[i] / x) for i in S)


def reduction(s, tau):
    T = tau + 1
    v = Fr((T + 2) ** 2, (T + 1) ** 2)
    ws = [Fr(1)] + [Fr(si) for si in s]
    Rs = [lambda n, v=v: v / (1 + 2 * n)] + [lambda n, si=si: Fr(si) / (1 + n / si) for si in s]
    gamma = 1 + Fr(2, (T + 1) ** 2)
    return ws, Rs, gamma


def s45b(max_m=5, max_s=6):
    inst = panels = bad = 0
    for m in range(1, max_m + 1):
        for s in itertools.combinations_with_replacement(range(1, max_s + 1), m):
            for tau in range(1, sum(s)):
                ws, Rs, gamma = reduction(s, tau)
                has_subset = any(sum(c) == tau for r in range(1, m + 1) for c in itertools.combinations(s, r))
                reach = False
                for r in range(1, m + 2):
                    for S in itertools.combinations(range(m + 1), r):
                        panels += 1
                        gS = gain(ws, Rs, S)
                        if gS >= gamma:
                            reach = True
                            # a panel reaches gamma only with gene 0 and other weights summing to tau
                            if not (0 in S and sum(ws[i] for i in S if i) == tau):
                                bad += 1
                if reach != has_subset:
                    bad += 1
                inst += 1
    add("S4.5b", f"SUBSET SUM reduction, exhaustive: m <= {max_m} integers in 1..{max_s}, every target 1 <= tau < sum",
        f"{inst} instances, {panels} panels, violations {bad}")
    # the identity gamma - G(x) = 2 (x - T)^2 / ((T + 1)^2 (x + 1)(x + 2)), symbolic
    x, T = sp.symbols("x T", positive=True)
    v = (T + 2) ** 2 / (T + 1) ** 2
    G = (x - 1) / (x + 1) + 2 * v / (x + 2)
    gam = 1 + 2 / (T + 1) ** 2
    ident = sp.simplify(gam - G - 2 * (x - T) ** 2 / ((T + 1) ** 2 * (x + 1) * (x + 2)))
    add("S4.5b", "identity gamma - G(x) = 2(x-T)^2 / ((T+1)^2 (x+1)(x+2)) (symbolic)", "PASS" if ident == 0 else "FAIL")
    return bad == 0 and ident == 0


if __name__ == "__main__":
    d2 = s28b()
    ok38 = s38b()
    ok45 = s45b()
    os.makedirs(os.path.join(ROOT, "results", "theory_checks"), exist_ok=True)
    path = os.path.join(ROOT, "results", "theory_checks", "exact_examples.tsv")
    with open(path, "w") as fh:
        fh.write("claim\tquantity\tvalue\n")
        for r in rows:
            fh.write("\t".join(str(c).replace("\n", " ") for c in r) + "\n")
    print("wrote", path, "S2.8b second difference", d2, "S3.8(b)", ok38, "S4.5b", ok45)
