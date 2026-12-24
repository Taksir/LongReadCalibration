"""Simulation: policies at equal long-read budget, count-level.

  python sim/run_sim.py --universe DIR/universe.pkl --out DIR/main --variant main [--workers 4] [--reps N]

One shard = one replicate (file rep_XXXX.pkl in the output directory). A finished shard is skipped on restart.
Settings come from sim/config.json (fixed before the runs); a variant is a nested override from config["variants"].

Per replicate:
 1. short reads: n_S,g ~ Poisson(real depth of Rep3), class counts ~ multinomial(n_S,g, A phi(theta)).
 2. design: short-read-only MAP usage and depth give every policy its inputs (or Rep4 expression, or the truth for
    the oracle). Panels are chosen for each panel size k and budget B.
 3. long reads: on-target reads (share eta of B) split among panel genes in proportion to expression times true capture
    efficiency; off-target reads (share 1 - eta) follow expression over all genes; no panel: all B reads follow
    expression. Class counts come from a per-gene stream (prefix property: more reads extend the same stream).
 4. estimation: joint MAP (voilr.estimate) for every gene that has long reads.
 5. errors per gene: squared error of usage, abundance-weighted relative error of isoform abundance.
"""
import argparse
import copy
import json
import os
import pickle
import sys
import time
from multiprocessing import Pool

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
from voilr import policies as P  # noqa: E402
from voilr.design import combine_long, gene_design  # noqa: E402
from voilr.estimate import estimate_gene  # noqa: E402

CFG = None
UNI = None   # list of gene dicts with derived arrays
META = None


def deep_merge(a, b):
    out = copy.deepcopy(a)
    for k, v in b.items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = deep_merge(out[k], v)
        else:
            out[k] = v
    return out


def load_config(variant, path=None):
    cfg = json.load(open(path or os.path.join(ROOT, "sim", "config.json")))
    var = cfg.get("variants", {}).get(variant, {}) if variant != "main" else {}
    cfg = deep_merge({k: v for k, v in cfg.items() if k != "variants"}, var)
    cfg["variant"] = variant
    return cfg


def init(universe_path, cfg):
    """Per-process initialisation: derived arrays of every gene."""
    global CFG, UNI, META
    CFG = cfg
    raw = pickle.load(open(universe_path, "rb"))
    tab = pd.read_csv(os.path.join(ROOT, "results", "sim", "universe.tsv"), sep="\t").set_index("gene_id")
    ff_t = cfg["long_reads"]["full_length_share"]
    ff_d = cfg["long_reads"]["design_full_length_share"]
    sig = cfg["capture"].get("sigma_log", 0.0)
    rng = np.random.default_rng([cfg["universe"]["seed"], 99])
    cap_true = np.exp(sig * rng.standard_normal(len(raw)) - sig**2 / 2) if sig > 0 else np.ones(len(raw))
    truth = cfg["truth"]["truth_run"]
    mols = np.array([u[f"mol_{truth}"] for u in raw])
    rho_true = mols / mols.sum()
    UNI = []
    for i, u in enumerate(raw):
        th = u[f"theta_{truth}"]
        Bt = combine_long(u["Bf"], u["Bt"], ff_t)
        Bd = Bt if ff_d == ff_t else combine_long(u["Bf"], u["Bt"], ff_d)
        eff = u["eff"]
        phi = th * eff / (eff @ th)
        pl = Bt @ th
        UNI.append(dict(gid=u["gene_id"], T=u["T"], A=u["A"], eff=eff, B=Bt, Bd=Bd, theta=th, phi=phi,
                        pS=u["A"] @ phi, cdfL=np.cumsum(pl / pl.sum()), nS=u[f"nS_{truth}"],
                        Gtrue=u[f"nS_{truth}"] / (eff @ th), u=u))
    K = tab.loc[[g["gid"] for g in UNI], "K_mq_code"].values.astype(float)
    META = dict(K=K, rho_true=rho_true, cap_true=cap_true, G=len(UNI), tab=tab.loc[[g["gid"] for g in UNI]])


def long_counts(g, n, seed):
    n = int(n)
    C = len(g["cdfL"])
    if n <= 0:
        return np.zeros(C)
    u = np.random.default_rng(seed).random(n)
    idx = np.minimum(np.searchsorted(g["cdfL"], u, side="right"), C - 1)
    return np.bincount(idx, minlength=C).astype(float)


def errs(g, th_hat, nS_obs):
    th = g["theta"]
    sq = float(((th_hat - th) ** 2).sum())
    Ghat = nS_obs / (g["eff"] @ th_hat)
    wre = float(np.abs(Ghat * th_hat - g["Gtrue"] * th).sum() / g["Gtrue"])
    return sq, wre


def estimate(g, y, z, a, th0):
    tol, maxit = CFG["estimator"]["tol"], CFG["estimator"]["maxit"]
    return estimate_gene(g["A"], g["eff"], g["B"], y, z, a, th0, maxit, tol)[0]


def design_arrays(thetas, nSs, rho, cap, K, a, extras=None):
    """Design object from per-gene usage and depth."""
    cs, ms, R0, d1 = [], [], [], []
    for g, th, nS in zip(UNI, thetas, nSs):
        d = gene_design(g["A"], g["eff"], g["Bd"], th, max(nS, 1.0), a)
        cs.append(d["c"])
        ms.append(d["m"])
        R0.append(d["R0"])
        d1.append(d["delta1"])
    C, M = P.pack_curves(cs, ms)
    return P.Design(K=K, rho=rho, cap=cap, R0=np.array(R0), c=C, m=M, delta1=np.array(d1), extra=extras or {})


def mc_gene(gi, th, nS, y_seed, a, grid, nd):
    """Plug-in preposterior curve of one gene by simulation from usage `th` and depth `nS` (no Fisher form).
    Returns (c, m) with R(n) = c0 + c1 / (1 + n m1): gain(n) = R(0) - R(n) fitted on the grid by least squares."""
    g = UNI[gi]
    eff = g["eff"]
    phi = th * eff / (eff @ th)
    pS = g["A"] @ phi
    pL = g["B"] @ th
    cdf = np.cumsum(pL / pL.sum())
    ngr = np.array(grid, float)
    e0 = np.zeros(nd)
    en = np.zeros((nd, len(grid)))
    for j in range(nd):
        rng = np.random.default_rng([y_seed, gi, j])
        y = rng.multinomial(int(max(round(nS), 1)), pS / pS.sum()).astype(float)
        th0 = estimate_gene(g["A"], eff, g["B"], y, None, a, th)[0]
        e0[j] = ((th0 - th) ** 2).sum()
        u = rng.random(int(max(grid)))
        idx = np.minimum(np.searchsorted(cdf, u, side="right"), len(cdf) - 1)
        for q, n in enumerate(grid):
            z = np.bincount(idx[:n], minlength=len(cdf)).astype(float)
            thn = estimate_gene(g["A"], eff, g["B"], y, z, a, th0)[0]
            en[j, q] = ((thn - th) ** 2).sum()
    R0 = e0.mean()
    gains = np.maximum.accumulate(np.clip(R0 - en.mean(0), 0, R0))
    best = (np.inf, 0.0, 1e-7)
    for m in np.logspace(-7, 1, 100):
        sh = ngr * m / (1 + ngr * m)
        c1 = float(np.clip((gains * sh).sum() / (sh * sh).sum(), 0, R0))
        sse = float(((gains - c1 * sh) ** 2).sum())
        if sse < best[0]:
            best = (sse, c1, m)
    _, c1, m = best
    return np.array([c1, max(R0 - c1, 1e-300)]), np.array([m, 0.0])


def mc_design(base, thetas, nSs, y_seed, a, mc_cfg):
    cs, ms = [], []
    for gi, (th, nS) in enumerate(zip(thetas, nSs)):
        c, m = mc_gene(gi, th, nS, y_seed, a, mc_cfg["grid"], mc_cfg["draws"])
        cs.append(c)
        ms.append(m)
    C, M = P.pack_curves(cs, ms)
    return P.Design(K=base.K, rho=base.rho, cap=base.cap, R0=C.sum(1), c=C, m=M, delta1=(C * M).sum(1))


def _oracle_mc_gene(gi):
    mc = CFG["oracle_mc"]
    g = UNI[gi]
    return mc_gene(gi, g["theta"], g["nS"], CFG["seeds"]["policy"] * 7919, CFG["prior_a"], mc["grid"], mc["draws"])


_ORACLE = {}


def run_rep(r):
    """One replicate. Returns a dict of per-gene error arrays and panel indices per scenario."""
    cfg = CFG
    t0 = time.time()
    G = META["G"]
    a = cfg["prior_a"]
    seeds = cfg["seeds"]
    eta = cfg["capture"]["on_target_fraction"]
    ks = cfg["panel_sizes"]
    bs = [int(round(b * G)) for b in cfg["budgets_per_gene"]]
    pol = cfg["policies"]
    rho_true, cap_true, K = META["rho_true"], META["cap_true"], META["K"]
    w_true = cap_true * rho_true
    out = dict(rep=r, err_sq={}, err_wre={}, panel={}, info={})

    # 1. short reads (common to every policy)
    ys, nobs, th0s = [], [], []
    for i, g in enumerate(UNI):
        rng = np.random.default_rng([seeds["short_reads"], r, i])
        n = max(int(rng.poisson(g["nS"])), 3)
        y = rng.multinomial(n, g["pS"] / g["pS"].sum()).astype(float)
        ys.append(y)
        nobs.append(float(n))
        th0s.append(estimate(g, y, None, a, None))
    nobs = np.array(nobs)
    out["err_sq"]["short"] = np.array([errs(g, t, n)[0] for g, t, n in zip(UNI, th0s, nobs)], np.float32)
    out["err_wre"]["short"] = np.array([errs(g, t, n)[1] for g, t, n in zip(UNI, th0s, nobs)], np.float32)

    # 2. design inputs
    src = cfg["design"]["source"]
    pf = cfg["design"]["pilot_fraction"]
    cap_d = cap_true if cfg["capture"].get("design_knows", False) else np.ones(G)
    if src == "observed":
        if pf < 1.0:
            th_d, n_d = [], []
            for i, g in enumerate(UNI):
                rng = np.random.default_rng([seeds["short_reads"], r, i, 7])
                yp = rng.binomial(ys[i].astype(int), pf).astype(float)
                if yp.sum() < 1:
                    # empty pilot: flat usage and depth 0 (the design floors depth at 1); nothing from the other reads
                    th_d.append(np.full(g["T"], 1.0 / g["T"]))
                    n_d.append(0.0)
                    continue
                # the pilot fit starts from the default start, not from the fit to all reads (2026-12-11)
                th_d.append(estimate(g, yp, None, a, None))
                n_d.append(yp.sum() / pf)
            n_d = np.array(n_d)
        else:
            th_d, n_d = th0s, nobs
        mol_d = np.array([n / (g["eff"] @ t) for g, t, n in zip(UNI, th_d, n_d)])
    elif src == "independent":
        # design sees a second draw of the short reads, independent of the evaluated one
        th_d, n_d = [], []
        for i, g in enumerate(UNI):
            rng = np.random.default_rng([seeds["short_reads"], r, i, 99])
            n = max(int(rng.poisson(g["nS"])), 3)
            y = rng.multinomial(n, g["pS"] / g["pS"].sum()).astype(float)
            th_d.append(estimate(g, y, None, a, None))
            n_d.append(float(n))
        n_d = np.array(n_d)
        mol_d = np.array([n / (g["eff"] @ t) for g, t, n in zip(UNI, th_d, n_d)])
    else:
        key = src
        th_d = [g["u"][f"theta_{key}"] for g in UNI]
        n_d = np.array([max(g["u"][f"nS_{key}"], 1.0) for g in UNI])
        mol_d = np.array([g["u"][f"mol_{key}"] for g in UNI]) + 1e-12
    rho_d = mol_d / mol_d.sum()
    d_obs = design_arrays(th_d, n_d, rho_d, cap_d, K, a, extras={"nS": np.asarray(n_d, float)})
    # --only: run a subset of the policies; seeds keep the index of each policy in the full list
    act = set(cfg.get("_only") or pol)
    if "oracle" in act or "oracle_free" in act:
        if "oracle" not in _ORACLE:
            th_t = [g["theta"] for g in UNI]
            n_t = np.array([g["nS"] for g in UNI])
            _ORACLE["oracle"] = design_arrays(th_t, n_t, rho_true, cap_true, K, a)
        d_or = _ORACLE["oracle"]
    d_mc = None
    if "oracle_mc" in act:
        if "oracle_mc" not in _ORACLE:
            cs, ms = pickle.load(open(os.path.join(cfg["_out"], "oracle_mc.pkl"), "rb"))
            C, M = P.pack_curves(cs, ms)
            _ORACLE["oracle_mc"] = P.Design(K=K, rho=rho_true, cap=cap_true, R0=C.sum(1), c=C, m=M,
                                            delta1=(C * M).sum(1))
        d_omc = _ORACLE["oracle_mc"]
    if "voi_capacity_mc" in act:
        d_mc = mc_design(d_obs, th_d, n_d, seeds["policy"] * 1000 + r, a, cfg["voi_capacity_mc"])

    # 3. panels and allocations
    qs = cfg["K_expr_quantiles"]
    _grid = {}

    def grid_panel(k, B):
        if (k, B) not in _grid:
            _grid[(k, B)] = P.voi_capacity(d_obs, k, eta * B, cfg["voi_capacity"]["delta"], cfg["voi_capacity"]["polish"])
        return _grid[(k, B)]

    panel_fn = {
        "uniform": lambda k, B, rng: P.pol_uniform(d_obs, k, rng),
        "K": lambda k, B, rng: P.pol_K(d_obs, k),
        "K_expr50": lambda k, B, rng: P.pol_K_expr(d_obs, k, qs["main"]),
        "K_expr25": lambda k, B, rng: P.pol_K_expr(d_obs, k, qs["other"][0]),
        "K_expr75": lambda k, B, rng: P.pol_K_expr(d_obs, k, qs["other"][1]),
        "expr": lambda k, B, rng: P.pol_expr(d_obs, k),
        "invvar": lambda k, B, rng: P.pol_invvar(d_obs, k),
        "voi_first": lambda k, B, rng: P.pol_voi_first(d_obs, k),
        "voi_capacity": lambda k, B, rng: grid_panel(k, B),
        "lowdepth": lambda k, B, rng: P.pol_lowdepth(d_obs, k),
        # matched size: the k' genes of largest variance, k' = number of genes in the capacity-grid panel
        "invvar_gridsize": lambda k, B, rng: P.pol_invvar(d_obs, len(grid_panel(k, B))),
    }
    if d_mc is not None:
        panel_fn["voi_capacity_mc"] = lambda k, B, rng: P.voi_capacity(d_mc, k, eta * B, cfg["voi_capacity"]["delta"],
                                                                       cfg["voi_capacity"]["polish"])
    if "oracle_mc" in act:
        panel_fn["oracle_mc"] = lambda k, B, rng: P.voi_capacity(d_omc, k, eta * B, cfg["voi_capacity"]["delta"],
                                                                 cfg["voi_capacity"]["polish"])
    if "oracle" in act:
        panel_fn["oracle"] = lambda k, B, rng: P.voi_capacity(d_or, k, eta * B, cfg["voi_capacity"]["delta"],
                                                              cfg["voi_capacity"]["polish"])

    def run_genes(idx, nvec, seed_base):
        """MAP errors for genes idx with nvec reads each. Returns (sq, wre) arrays aligned with idx."""
        sq, wre = np.zeros(len(idx)), np.zeros(len(idx))
        for q, (i, n) in enumerate(zip(idx, nvec)):
            g = UNI[i]
            if n <= 0:
                sq[q], wre[q] = out["err_sq"]["short"][i], out["err_wre"]["short"][i]
                continue
            z = long_counts(g, n, [seeds["long_reads"], r, i])
            th = estimate(g, ys[i], z, a, th0s[i])
            sq[q], wre[q] = errs(g, th, nobs[i])
        return sq, wre

    allG = np.arange(G)
    for bi, B in enumerate(bs):
        # off-target (background) reads, common to all panel policies of this budget
        rng_bg = np.random.default_rng([seeds["allocation"], r, bi, 0])
        bg = rng_bg.multinomial(int(round((1 - eta) * B)), rho_true)
        sq_bg, wre_bg = run_genes(allG, bg, None)
        out["info"][f"bg_reads_B{B}"] = int(bg.sum())
        if "none" in act:
            rng_n = np.random.default_rng([seeds["allocation"], r, bi, 1])
            n_none = rng_n.multinomial(B, rho_true)
            s, w = run_genes(allG, n_none, None)
            out["err_sq"][("none", 0, B)], out["err_wre"][("none", 0, B)] = s.astype(np.float32), w.astype(np.float32)
        if "oracle_free" in act:
            nf = P.round_allocation(P.free_allocation(d_or, B), B)
            s, w = run_genes(allG, nf, None)
            out["err_sq"][("oracle_free", 0, B)], out["err_wre"][("oracle_free", 0, B)] = (s.astype(np.float32),
                                                                                            w.astype(np.float32))
        for ki, k in enumerate(ks):
            for pi, name in enumerate(pol):
                if name not in panel_fn or name not in act:
                    continue
                rng_p = np.random.default_rng([seeds["policy"], r, ki, 3])
                S = np.asarray(panel_fn[name](k, B, rng_p), int)
                rng_a = np.random.default_rng([seeds["allocation"], r, bi, 10 + ki, pi])
                pw = w_true[S] / w_true[S].sum()
                on = np.zeros(G, int)
                on[S] = rng_a.multinomial(int(round(eta * B)), pw)
                nvec = bg + on
                sq, wre = sq_bg.copy(), wre_bg.copy()
                s, w = run_genes(S, nvec[S], None)
                sq[S], wre[S] = s, w
                key = (name, k, B)
                out["err_sq"][key], out["err_wre"][key] = sq.astype(np.float32), wre.astype(np.float32)
                out["panel"][key] = S.astype(np.int32)
    out["secs"] = time.time() - t0
    return out


def _work(args):
    r, path = args
    if os.path.exists(path):
        return path
    res = run_rep(r)
    tmp = path + ".tmp"
    pickle.dump(res, open(tmp, "wb"))
    os.replace(tmp, path)
    return path


def _init(universe, cfg):
    init(universe, cfg)


def META_N(universe):
    return pickle.load(open(universe, "rb"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--universe", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant", default="main")
    ap.add_argument("--config", default=None)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--reps", type=int, default=None)
    ap.add_argument("--only", default=None, help="comma-separated subset of the policies (seeds unchanged)")
    a = ap.parse_args()
    cfg = load_config(a.variant, a.config)
    if a.only:
        cfg["_only"] = a.only.split(",")
        unknown = set(cfg["_only"]) - set(cfg["policies"])
        if unknown:
            raise SystemExit(f"--only names policies that the variant does not list: {sorted(unknown)}")
    n = a.reps or cfg["replicates"]
    os.makedirs(a.out, exist_ok=True)
    json.dump(cfg, open(os.path.join(a.out, "config_used.json"), "w"), indent=1)
    cfg["_out"] = a.out
    jobs = [(r, os.path.join(a.out, f"rep_{r:04d}.pkl")) for r in range(n)]
    with Pool(a.workers, initializer=_init, initargs=(a.universe, cfg)) as p:
        omc = os.path.join(a.out, "oracle_mc.pkl")
        if "oracle_mc" in (cfg.get("_only") or cfg["policies"]) and not os.path.exists(omc):
            res = p.map(_oracle_mc_gene, range(len(META_N(a.universe))), chunksize=16)
            pickle.dump(([c for c, m in res], [m for c, m in res]), open(omc + ".tmp", "wb"))
            os.replace(omc + ".tmp", omc)
        for k, path in enumerate(p.imap_unordered(_work, jobs)):
            print(k + 1, "/", n, path, flush=True)


if __name__ == "__main__":
    main()
