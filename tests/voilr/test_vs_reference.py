"""voilr must agree with the toy reference theory/checks/genemodel.py on its toy genes."""
import os
import sys

import numpy as np
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.join(ROOT, "theory", "checks"))
import genemodel as ref  # noqa: E402
from voilr import (fisher_long, fisher_short_theta, first_read_value, kvalue, long_read_matrix,  # noqa: E402
                   short_region_matrix, tangent_basis)

L = 150
GENES = {
    "combo": [[(0, 200), (300, 400), (700, 1700), (1800, 1900), (2200, 2400)],
              [(0, 200), (300, 400), (700, 1700), (2000, 2100), (2200, 2400)],
              [(0, 200), (500, 600), (700, 1700), (1800, 1900), (2200, 2400)],
              [(0, 200), (500, 600), (700, 1700), (2000, 2100), (2200, 2400)]],
    "alt5": [[(0, 120), (300, 2300)], [(150, 270), (300, 2300)]],
    "alt3": [[(0, 2000), (2100, 2500)], [(0, 2000), (2600, 3000)]],
    "cassette": [[(0, 800), (900, 1000), (1100, 2000)], [(0, 800), (1100, 2000)]],
    "three": [[(0, 500), (600, 700), (800, 1300)], [(0, 500), (800, 1300)], [(0, 500), (600, 700), (750, 1300)]],
}


def rows_sorted(M):
    return M[np.lexsort(M.T[::-1])]


@pytest.mark.parametrize("name", list(GENES))
def test_short_regions_match_reference(name):
    g = GENES[name]
    A, eff, _ = short_region_matrix(g, L)
    Ar, _, _, _, effr = ref.short_read_matrices(g, L)
    assert np.allclose(eff, effr)
    assert np.allclose(rows_sorted(A), rows_sorted(Ar))
    assert np.allclose(A.sum(0), 1.0)
    assert abs(kvalue(A)[0] - ref.kvalue(Ar)) < 1e-8


@pytest.mark.parametrize("name", list(GENES))
@pytest.mark.parametrize("ff", [0.05, 0.5, 1.0])
def test_long_matrix_matches_reference(name, ff):
    g = GENES[name]
    B, _ = long_read_matrix(g, ff, 100)
    Br, _ = ref.long_read_matrix(g, ff, 100)
    assert np.allclose(rows_sorted(B), rows_sorted(Br))
    assert np.allclose(B.sum(0), 1.0)


@pytest.mark.parametrize("name", list(GENES))
def test_fisher_and_value_match_reference(name):
    g = GENES[name]
    T = len(g)
    U = tangent_basis(T)
    th = np.linspace(1, 2, T)
    th /= th.sum()
    A, eff, _ = short_region_matrix(g, L)
    Ar, _, _, _, effr = ref.short_read_matrices(g, L)
    B, _ = long_read_matrix(g, 0.3, 100)
    Br, _ = ref.long_read_matrix(g, 0.3, 100)
    IS = fisher_short_theta(A, th, eff, U)
    ISr = ref.fisher_short_theta(Ar, th, effr, U)
    assert np.allclose(IS, ISr, atol=1e-9)
    IL, p, GL = fisher_long(B, th, U)
    assert np.allclose(IL, ref.fisher_linear(Br, th, U), atol=1e-9)
    J = np.eye(T - 1) + 1000 * IS
    d1, d = first_read_value(J, B, th, U, GL, p)
    assert np.isclose(d1, ref.voi_one_read(J, Br, th, U, np.eye(T - 1)), rtol=1e-9)
    assert np.isclose(d, ref.voi_derivative(J, ref.fisher_linear(Br, th, U), np.eye(T - 1)), rtol=1e-9)
    assert d1 <= d + 1e-12
