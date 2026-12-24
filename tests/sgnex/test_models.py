"""Read-class lookups of sgnex.models agree with the class matrices of voilr.matrices."""
import numpy as np

from sgnex.models import long_start_keys, short_structure, short_window_key
from voilr.matrices import long_read_components, short_region_matrix

# A (AC), B (AD), C (BC), D (BD) with a 1000 bp middle exon, as in the toy gene "combo", plus a skipped-exon gene.
COMBO = [
    [(0, 300), (1000, 1400), (2000, 2400)],
    [(0, 300), (1000, 1400), (3000, 3400)],
    [(500, 800), (1000, 1400), (2000, 2400)],
    [(500, 800), (1000, 1400), (3000, 3400)],
]
SKIP = [
    [(0, 300), (400, 500), (600, 900)],
    [(0, 300), (600, 900)],
    [(0, 280), (400, 500), (600, 900)],
]


def _n(iso):
    return sum(e - s for s, e in iso)


def test_long_keys_match_B():
    for isos in (COMBO, SKIP):
        min_len = 100
        Bf, Bt, bkeys = long_read_components(isos, min_len)
        keys, steps = long_start_keys(isos, min_len)
        for t, iso in enumerate(isos):
            n = _n(iso)
            lo, ki = steps[t]
            cnt_full = {}
            cnt_tr = {}
            for u in range(0, n):
                k = keys[ki[np.searchsorted(lo, u, side="right") - 1]]
                if u == 0:
                    cnt_full[k] = 1.0
                elif u <= n - min_len:
                    cnt_tr[k] = cnt_tr.get(k, 0) + 1.0 / (n - min_len)
            for r, k in enumerate(bkeys):
                assert abs(Bf[r, t] - cnt_full.get(k, 0.0)) < 1e-12
                assert abs(Bt[r, t] - cnt_tr.get(k, 0.0)) < 1e-9
            assert set(cnt_full) | set(cnt_tr) <= set(bkeys)


def test_short_keys_match_A():
    for isos in (COMBO, SKIP):
        L = 150
        A, eff, rkeys = short_region_matrix(isos, L)
        struct = short_structure(isos)
        for t, iso in enumerate(isos):
            n = _n(iso)
            cnt = {}
            for p in range(0, n - L + 1):
                k = short_window_key(struct[t], p, L)
                cnt[k] = cnt.get(k, 0) + 1
            for r, k in enumerate(rkeys):
                assert abs(A[r, t] * eff[t] - cnt.get(k, 0)) < 1e-9
            assert set(cnt) <= set(rkeys)
