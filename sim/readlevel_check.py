"""Read-level check of the class model used by the count-level simulation.

  python sim/readlevel_check.py --universe DIR/universe.pkl --out results/sim/readlevel_check.tsv

For a random subset of genes, reads are generated from transcript coordinates and classified by routines that do not
use src/voilr/matrices.py:

 * short reads: isoform ~ phi = theta l~ / (l~^T theta), start uniform on the l~_t possible positions, the read covers
   L consecutive transcript bases; its class is the sequence of genomic fragments (cut at every exon boundary of the
   gene) that it covers.
 * long reads (3'-anchored, as in model statement M3): isoform ~ theta; with probability f the read is full length
   (starts at the 5' end), otherwise it starts at a position u uniform on 1..l_t - min_len and runs to the 3' end.
   Its class is the set of isoforms that contain the read's bases as one contiguous stretch (checked base by base along
   the transcript, not by exon-chain matching).

Empirical class frequencies of N reads are compared with the class probabilities A phi and B theta of the class
matrices, with a chi-square test (cells with expected count below 5 pooled) and the total variation distance. The
exact class probabilities (enumeration over all start positions) are also compared with the matrices.
"""
import argparse
import json
import os
import pickle
import sys

import numpy as np
import pandas as pd
from scipy import stats

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
from voilr import long_read_components, short_region_matrix  # noqa: E402
from voilr.design import combine_long  # noqa: E402


def tpos(iso):
    return np.concatenate([np.arange(s, e) for s, e in iso])


def short_class_table(isos, L):
    """For every isoform t and start j: the key (tuple of fragment ids covered). Returns list of dict key -> count."""
    bp = np.array(sorted({x for iso in isos for ex in iso for x in ex}))
    tabs = []
    for iso in isos:
        pos = tpos(iso)
        frag = np.searchsorted(bp, pos, side="right") - 1
        n = len(pos)
        cnt = {}
        for j in range(n - L + 1):
            w = frag[j:j + L]
            ch = np.concatenate([[True], w[1:] != w[:-1]])
            key = tuple(w[ch].tolist())
            cnt[key] = cnt.get(key, 0) + 1
        tabs.append(cnt)
    return tabs


def long_class_sets(isos, min_len):
    """For every isoform t: threshold per other isoform v, class(t, u) = {t} + {v: thr_v(t) < u}. u = 0 is full length."""
    T = len(isos)
    poss = [tpos(iso) for iso in isos]
    res = []
    for t in range(T):
        pt = poss[t]
        n = len(pt)
        thr = {}
        for v in range(T):
            if v == t:
                continue
            pv = poss[v]
            ix = np.searchsorted(pv, pt)
            present = (ix < len(pv)) & (pv[np.minimum(ix, len(pv) - 1)] == pt)
            bad = ~present
            bad[:-1] |= present[:-1] & present[1:] & (ix[1:] != ix[:-1] + 1)
            bad[:-1] |= ~present[1:] & present[:-1]
            idx = np.nonzero(bad)[0]
            thr[v] = int(idx.max()) if len(idx) else -1
        res.append((n, thr))
    return res


def class_of(t, u, sets):
    n, thr = sets[t]
    return tuple(sorted([t] + [v for v, th in thr.items() if th < u]))


def exact_long_probs(isos, theta, f, min_len, sets):
    T = len(isos)
    probs = {}
    for t in range(T):
        n, thr = sets[t]
        nst = n - min_len
        if nst < 1:
            probs[class_of(t, 0, sets)] = probs.get(class_of(t, 0, sets), 0) + theta[t]
            continue
        k0 = class_of(t, 0, sets)
        probs[k0] = probs.get(k0, 0) + theta[t] * f
        # truncated: u uniform on 1..nst; classes change only at thresholds
        cuts = sorted({max(th + 1, 1) for th in thr.values() if th + 1 <= nst} | {1})
        cuts.append(nst + 1)
        for lo, hi in zip(cuts[:-1], cuts[1:]):
            k = class_of(t, lo, sets)
            probs[k] = probs.get(k, 0) + theta[t] * (1 - f) * (hi - lo) / nst
    return probs


def compare(emp_counts, exp_probs, n):
    keys = sorted(set(emp_counts) | set(exp_probs), key=str)
    o = np.array([emp_counts.get(k, 0) for k in keys], float)
    e = np.array([exp_probs.get(k, 0.0) for k in keys]) * n
    big = e >= 5
    obs, exp = list(o[big]), list(e[big])
    to, te = float(o[~big].sum()), float(e[~big].sum())
    if te >= 5 or not obs:
        obs.append(to)
        exp.append(te)
    else:
        obs[-1] += to
        exp[-1] += te
    obs, exp = np.array(obs), np.array(exp)
    exp = exp * obs.sum() / exp.sum()
    chi = float(((obs - exp) ** 2 / exp).sum())
    dof = max(len(obs) - 1, 1)
    p = float(stats.chi2.sf(chi, dof))
    tv = float(0.5 * np.abs(o / n - e / n).sum())
    return chi, dof, p, tv


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--universe", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--genes", type=int, default=None)
    a = ap.parse_args()
    cfg = json.load(open(os.path.join(ROOT, "sim", "config.json")))
    rc = cfg["readlevel_check"]
    L, ml = cfg["short_read_length"], cfg["long_reads"]["min_len"]
    f = cfg["long_reads"]["full_length_share"]
    raw = pickle.load(open(a.universe, "rb"))
    rng = np.random.default_rng(rc["seed"])
    tot_len = np.array([sum(sum(e - s for s, e in iso) for iso in u["isos"]) for u in raw])
    ok = np.nonzero(tot_len <= 120000)[0]
    pick = np.sort(rng.choice(ok, a.genes or rc["genes"], replace=False))
    rows = []
    for gi in pick:
        u = raw[gi]
        isos, th, eff = u["isos"], u["theta_rep3"], u["eff"]
        T = len(isos)
        A, eff_m, keysA = short_region_matrix(isos, L)
        Bf, Bt, keysB = long_read_components(isos, ml)
        B = combine_long(Bf, Bt, f)
        phi = th * eff / (eff @ th)
        pA = A @ phi
        pB = B @ th
        # ---- exact class probabilities from the read-level definition
        tabs = short_class_table(isos, L)
        ex_s = {}
        for t in range(T):
            for k, c in tabs[t].items():
                ex_s[k] = ex_s.get(k, 0.0) + phi[t] * c / sum(tabs[t].values())
        sets = long_class_sets(isos, ml)
        ex_l = exact_long_probs(isos, th, f, ml, sets)
        mat_s = {tuple(k): p for k, p in zip(keysA, pA)}
        mat_l = {tuple(k): p for k, p in zip(keysB, pB)}
        d_s = max(abs(ex_s.get(k, 0) - mat_s.get(k, 0)) for k in set(ex_s) | set(mat_s))
        d_l = max(abs(ex_l.get(k, 0) - mat_l.get(k, 0)) for k in set(ex_l) | set(mat_l))
        # ---- sampled reads
        N = rc["reads_per_gene"]
        r = np.random.default_rng([rc["seed"], int(gi)])
        # short
        tt = r.choice(T, N, p=phi / phi.sum())
        emp_s = {}
        for t in range(T):
            nt = int((tt == t).sum())
            if nt == 0:
                continue
            ks = list(tabs[t].keys())
            ps = np.array([tabs[t][k] for k in ks], float)
            draw = r.multinomial(nt, ps / ps.sum())
            for k, c in zip(ks, draw):
                if c:
                    emp_s[k] = emp_s.get(k, 0) + int(c)
        # long: sample u explicitly per read
        tl = r.choice(T, N, p=th / th.sum())
        emp_l = {}
        for t in range(T):
            nt = int((tl == t).sum())
            if nt == 0:
                continue
            n, thr = sets[t]
            nst = n - ml
            full = r.random(nt) < f if nst >= 1 else np.ones(nt, bool)
            us = np.where(full, 0, r.integers(1, max(nst, 1) + 1, nt))
            vals, cnts = np.unique(us, return_counts=True)
            for uu, c in zip(vals, cnts):
                k = class_of(t, int(uu), sets)
                emp_l[k] = emp_l.get(k, 0) + int(c)
        cs, ds, ps_, tvs = compare(emp_s, mat_s, N)
        cl, dl, pl_, tvl = compare(emp_l, mat_l, N)
        rows.append(dict(gene_id=u["gene_id"], T=T, short_classes=len(keysA), long_classes=len(keysB),
                         max_abs_diff_short_exact=d_s, max_abs_diff_long_exact=d_l, reads=N,
                         chi2_short=cs, dof_short=ds, p_short=ps_, tv_short=tvs,
                         chi2_long=cl, dof_long=dl, p_long=pl_, tv_long=tvl))
        print(u["gene_id"], T, f"{d_s:.1e} {d_l:.1e} p_s={ps_:.3f} p_l={pl_:.3f}", flush=True)
    pd.DataFrame(rows).to_csv(a.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
