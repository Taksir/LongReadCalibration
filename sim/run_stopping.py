"""Stopping-rule replay on the simulation.

  python sim/run_stopping.py --universe DIR/universe.pkl --out DIR/stopping [--workers 4] [--reps N]

Settings: sim/stopping_config.json and sim/stopping_lambda.json (both committed before the first run), simulation
settings from sim/config.json (variant main). One shard = one replicate. Per replicate and panel size k:
 1. short reads and design exactly as in the main run (same seeds), panel = voi_capacity at the reference budget;
 2. one on-target read sequence: each read picks a panel gene with probability w_g / W(S) (true weights, capture 1), then a
    class from the gene's truncation-aware long-read class distribution; a gene's reads are a prefix of one stream;
 3. at every batch boundary N_j (geometric grid): joint MAP of every panel gene from all reads so far, plug-in risk curves
    at the estimate (Fisher form), realised squared error;
 4. stored for the analysis: realised error sum over panel genes, plug-in run risk at every grid point, plug-in marginal
    values (derivative form and hybrid form), true curves and shares, the pilot curves for the planned stop, and for each
    lambda the realised error at the planned stop and at the Fisher oracle stop.
The rules themselves are applied in sim/analyze_stopping.py from the stored arrays.
"""
import argparse
import json
import os
import pickle
import sys
import time
from multiprocessing import Pool

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.join(ROOT, "sim"))
import numpy as np  # noqa: E402

import run_sim as RS  # noqa: E402
from voilr import policies as P  # noqa: E402
from voilr import stopping as ST  # noqa: E402

SC = None
LAM = None
TRUE = {}


def grid_for(k):
    b = SC["batches"]
    N0 = b["pilot_reads_per_panel_gene"] * k
    Nmax = b["max_reads_per_panel_gene"] * k
    g = [float(N0)]
    while g[-1] * b["factor"] <= Nmax:
        g.append(g[-1] * b["factor"])
    return np.round(np.array(g)).astype(int)


def _init(universe, cfg, sc, lam):
    global SC, LAM
    SC, LAM = sc, lam
    cfg["_out"] = ""
    RS.init(universe, cfg)


def true_design():
    if "d" not in TRUE:
        cfg = RS.CFG
        th = [g["theta"] for g in RS.UNI]
        nS = np.array([g["nS"] for g in RS.UNI])
        TRUE["d"] = RS.design_arrays(th, nS, RS.META["rho_true"], RS.META["cap_true"], RS.META["K"], cfg["prior_a"])
    return TRUE["d"]


def run_rep(r):
    t0 = time.time()
    cfg = RS.CFG
    G = RS.META["G"]
    a = cfg["prior_a"]
    seeds = cfg["seeds"]
    eta = cfg["capture"]["on_target_fraction"]
    B = int(round(SC["panel_reference_budget_per_gene"] * G))
    K, rho_true, cap_true = RS.META["K"], RS.META["rho_true"], RS.META["cap_true"]
    w_true = cap_true * rho_true
    # short reads and design: identical to run_rep of sim/run_sim.py (same seeds)
    ys, nobs, th0s = [], [], []
    for i, g in enumerate(RS.UNI):
        rng = np.random.default_rng([seeds["short_reads"], r, i])
        n = max(int(rng.poisson(g["nS"])), 3)
        y = rng.multinomial(n, g["pS"] / g["pS"].sum()).astype(float)
        ys.append(y)
        nobs.append(float(n))
        th0s.append(RS.estimate(g, y, None, a, None))
    nobs = np.array(nobs)
    mol_d = np.array([n / (g["eff"] @ t) for g, t, n in zip(RS.UNI, th0s, nobs)])
    d_obs = RS.design_arrays(th0s, nobs, mol_d / mol_d.sum(), np.ones(G), K, a)
    d_true = true_design()
    out = dict(rep=r, panels={})
    for k in SC["panel_sizes"]:
        S = np.asarray(P.voi_capacity(d_obs, k, eta * B, cfg["voi_capacity"]["delta"], cfg["voi_capacity"]["polish"]), int)
        s_true = w_true[S] / w_true[S].sum()
        grid = grid_for(k)
        Nmax = int(grid[-1])
        rng = np.random.default_rng([SC["seeds"]["replay_picks"], r, k])
        picks = rng.choice(k, size=Nmax, p=s_true)
        cum = {int(N): np.bincount(picks[:N], minlength=k) for N in grid}
        # per-gene class streams (prefix property)
        streams = []
        for q, gi in enumerate(S):
            g = RS.UNI[gi]
            nmax_g = int((picks == q).sum())
            u = np.random.default_rng([SC["seeds"]["replay_long_reads"], r, int(gi)]).random(nmax_g)
            streams.append(np.minimum(np.searchsorted(g["cdfL"], u, side="right"), len(g["cdfL"]) - 1))

        def estimate_at(cnt, warm):
            th, err = [], 0.0
            for q, gi in enumerate(S):
                g = RS.UNI[gi]
                z = np.bincount(streams[q][:cnt[q]], minlength=len(g["cdfL"])).astype(float)
                t = RS.estimate(g, ys[gi], z, a, warm[q])
                th.append(t)
                err += float(((t - g["theta"]) ** 2).sum())
            return th, err

        J = len(grid)
        err = np.zeros(J)
        RShat = np.full((J, J), np.nan)
        DSd = np.zeros(J)
        DSh = np.zeros(J)
        frac_exact = np.zeros(J)
        sdr_max = np.zeros(J)
        warm = [th0s[gi] for gi in S]
        pilot = None
        for j, N in enumerate(grid):
            cnt = cum[int(N)]
            th, err[j] = estimate_at(cnt, warm)
            warm = th
            cvs = [ST.gene_curves(RS.UNI[gi]["A"], RS.UNI[gi]["eff"], RS.UNI[gi]["Bd"], th[q], nobs[gi], a)
                   for q, gi in enumerate(S)]
            Ch, Mh = P.pack_curves([cv["c"] for cv in cvs], [cv["m"] for cv in cvs])
            sh = cnt / N
            for jj in range(J):
                RShat[j, jj] = ST.run_risk(Ch, Mh, sh, float(grid[jj]))
            DSd[j] = ST.run_delta(Ch, Mh, sh, float(N))
            ex = 0
            dh = 0.0
            for q, cv in enumerate(cvs):
                v, used = ST.delta_hybrid(cv, float(cnt[q]), SC["regime_threshold"])
                dh += sh[q] * v
                ex += int(used)
            DSh[j] = dh
            frac_exact[j] = ex / k
            if j == 0:
                pilot = (Ch.copy(), Mh.copy(), sh.copy())
        Ct, Mt = d_true.c[S], d_true.m[S]
        RStrue = np.array([ST.run_risk(Ct, Mt, s_true, float(N)) for N in grid])
        DStrue = np.array([ST.run_delta(Ct, Mt, s_true, float(N)) for N in grid])
        # per lambda: planned stop and Fisher-oracle stop, with realised error at those N
        extra = {}
        for t, rec in LAM["lambda"][str(k)].items():
            lam = rec["lam"]
            N_plan = ST.solve_stop(pilot[0], pilot[1], pilot[2], lam, n_hi=Nmax)
            N_star = ST.solve_stop(Ct, Mt, s_true, lam, n_hi=Nmax)
            e = {}
            for key, Nv in (("plan", N_plan), ("star", N_star)):
                Ni = int(min(max(round(Nv), 0), Nmax))
                cnt = np.bincount(picks[:Ni], minlength=k) if Ni > 0 else np.zeros(k, int)
                if Ni == 0:
                    ee = float(sum(((th0s[gi] - RS.UNI[gi]["theta"]) ** 2).sum() for gi in S))
                else:
                    _, ee = estimate_at(cnt, [th0s[gi] for gi in S])
                e[key] = (Nv, ee)
            extra[t] = dict(lam=lam, N_plan=N_plan, N_star=N_star, err_plan=e["plan"][1], err_star=e["star"][1])
        err0 = float(sum(((th0s[gi] - RS.UNI[gi]["theta"]) ** 2).sum() for gi in S))
        out["panels"][k] = dict(S=S.astype(np.int32), grid=grid, err=err, err0=err0, RShat=RShat, DSd=DSd, DSh=DSh,
                                frac_exact=frac_exact, RStrue=RStrue, DStrue=DStrue, Ct=Ct, Mt=Mt, s_true=s_true,
                                pilot_C=pilot[0], pilot_M=pilot[1], pilot_s=pilot[2], extra=extra)
    out["secs"] = time.time() - t0
    return out


def _work(args):
    r, path = args
    if os.path.exists(path):
        return path
    res = run_rep(r)
    pickle.dump(res, open(path + ".tmp", "wb"))
    os.replace(path + ".tmp", path)
    return path


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--universe", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--reps", type=int, default=None)
    ap.add_argument("--sizes", type=int, nargs="*", default=None, help="restrict panel sizes (tests only)")
    a = ap.parse_args()
    sc = json.load(open(os.path.join(ROOT, "sim", "stopping_config.json")))
    lam = json.load(open(os.path.join(ROOT, "sim", "stopping_lambda.json")))
    if a.sizes:
        sc["panel_sizes"] = a.sizes
    cfg = RS.load_config(sc["variant"])
    os.makedirs(a.out, exist_ok=True)
    json.dump(dict(stopping_config=sc, lambda_file=lam), open(os.path.join(a.out, "config_used.json"), "w"), indent=1)
    n = a.reps or sc["replicates"]
    jobs = [(r, os.path.join(a.out, f"rep_{r:04d}.pkl")) for r in range(n)]
    with Pool(a.workers, initializer=_init, initargs=(a.universe, cfg, sc, lam)) as p:
        for i, path in enumerate(p.imap_unordered(_work, jobs)):
            print(i + 1, "/", n, path, flush=True)


if __name__ == "__main__":
    main()
