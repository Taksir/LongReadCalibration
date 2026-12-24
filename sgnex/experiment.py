"""Panel experiment on SG-NEx reduced counts. Restartable: one shard (file) per test configuration and replicate.

  python -m sgnex.experiment prep   --test I          # universe, truth, design (one pickle per test configuration)
  python -m sgnex.experiment run    --test I [--workers 4]
  python -m sgnex.experiment truth  --test I          # truth quality tables

Design inputs come from one Illumina replicate only. Truth is the long-read-only MAP usage of the pooled other ONT
replicates (same class matrices, same prior). The estimator is voilr.estimate.estimate_gene (joint MAP), shared with the simulation.
"""
import argparse
import json
import os
import pickle
import re
import sys
import time
from multiprocessing import Pool

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
sys.path[:0] = [os.path.join(ROOT, "src"), ROOT]
from sgnex import real  # noqa: E402
from voilr import policies as P  # noqa: E402
from voilr.design import code_free_K, combine_long, gene_design  # noqa: E402
from voilr.estimate import em_map, estimate_gene  # noqa: E402

CFG = json.load(open(os.path.join(HERE, "experiment.json")))
SGCFG = json.load(open(os.path.join(HERE, "config.json")))
WORK = os.environ.get("SGNEX_WORK", "/tmp/work")
REDUCE = os.environ.get("SGNEX_REDUCE_DIR", os.path.join(WORK, "reduced"))
G = {}   # globals filled by prep/run initialisers


def rep_of(sample):
    return int(re.search(r"replicate(\d+)", sample).group(1))


def samples_of(line):
    c = SGCFG["lines"][line]
    ont, ill = {}, {}
    for s in c["ont"]:
        ont.setdefault(rep_of(s), []).append(s)
    for s in c["illumina"]:
        ill[rep_of(s)] = s
    return ont, ill


def load_long_sum(samples, mats):
    z, nfull = {}, {}
    for s in samples:
        zs, nf, miss = real.load_long(os.path.join(REDUCE, f"{s}.long.tsv.gz"), mats)
        assert miss == 0, (s, miss)
        for g, v in zs.items():
            if g in z:
                z[g] = z[g] + v
                nfull[g] += nf[g]
            else:
                z[g], nfull[g] = v.copy(), nf[g]
    return z, nfull


def known_truth(gid, tids, spike_tab, mix):
    """Known usage of a sequin gene from the SG-NEx spike-in concentration table, or None."""
    c = []
    for t in tids:
        v = spike_tab.get((mix, t))
        if v is None or not np.isfinite(v) or v <= 0:
            return None
        c.append(v)
    c = np.array(c)
    return c / c.sum()


def est_long_only(eff, B, z, a, tol, maxit):
    """Long-read-only MAP with the shared EM (voilr.estimate.em_map). nS = 1e-6 stands for 'no short reads': the
    M-step of em_map divides by nS, so nS = 0 is not allowed; 1e-6 reads change the posterior by far less than the
    EM tolerance."""
    zs = np.nonzero(z)[0]
    T = B.shape[1]
    th, _ = em_map(B[zs], z[zs].astype(float), eff, 1e-6, a, np.full(T, 1.0 / T), maxit, tol)
    return th


def _prep_gene(gid):
    m = G["mats"][gid]
    ff = G["ff"]
    a = CFG["prior_a"]
    tol, maxit = CFG["estimator"]["tol"], CFG["estimator"]["maxit"]
    B = combine_long(m["Bf"], m["Bt"], ff)
    T = B.shape[1]
    y = G["y"][gid]
    nS = float(y.sum())
    zt = {k: v.get(gid) for k, v in G["truth_z"].items()}
    zpool = G["truth_z"]["pool"].get(gid)
    out = dict(gid=gid, T=T, A=m["A"], eff=m["eff"], B=B, Bf=m["Bf"], Bt=m["Bt"], y=y, nS=nS, tids=m["tids"],
               y_alt=G["y_alt"].get(gid),
               z_test=G["test_z"].get(gid, np.zeros(B.shape[0])))
    # truth: long-read-only MAP of the pooled other replicates
    zero_y = np.zeros(m["A"].shape[0])
    out["theta_truth"] = est_long_only(m["eff"], B, zpool, a, tol, maxit)
    out["theta_halves"] = {k: est_long_only(m["eff"], B, v, a, tol, maxit)
                           for k, v in zt.items() if k != "pool" and v is not None}
    out["theta_testfull"] = (est_long_only(m["eff"], B, out["z_test"], a, tol, maxit)
                             if out["z_test"].sum() > 0 else None)
    out["theta_short"] = estimate_gene(m["A"], m["eff"], B, y, None, a, None, maxit, tol)[0]
    out["rank_B"] = int(np.linalg.matrix_rank(B))
    out["n_truth"] = float(zpool.sum())
    return out


def _init_prep(mats, y, test_z, truth_z, ff, y_alt):
    G.update(mats=mats, y=y, test_z=test_z, truth_z=truth_z, ff=ff, y_alt=y_alt)


def prep(ti):
    t = CFG["tests"][ti]
    line = t["line"]
    ont, ill = samples_of(line)
    mats = real.load_mats(os.path.join(WORK, "mats.pkl"))
    test_s = ont[t["test_rep"]]
    others = {r: s for r, s in ont.items() if r != t["test_rep"]}
    test_z, test_full = load_long_sum(test_s, mats)
    truth_z = {}
    pool, pool_full = {}, {}
    for r, ss in others.items():
        z, nf = load_long_sum(ss, mats)
        truth_z[f"rep{r}"] = z
        for g, v in z.items():
            pool[g] = pool.get(g, 0) + v
            pool_full[g] = pool_full.get(g, 0) + nf[g]
    truth_z["pool"] = pool
    ff = float(sum(pool_full.values()) / sum(v.sum() for v in pool.values()))
    y, miss = real.load_short(os.path.join(REDUCE, f"{ill[t['design_illumina_rep']]}.short.tsv.gz"), mats)
    y_alt = {}
    if t.get("alt_design_illumina_rep"):
        y_alt, _ = real.load_short(os.path.join(REDUCE, f"{ill[t['alt_design_illumina_rep']]}.short.tsv.gz"), mats)
    cand = [g for g in y if y[g].sum() >= CFG["min_short_reads_design"] and g in pool
            and pool[g].sum() >= CFG["min_long_reads_truth"]]
    print(f"test {ti} {line} rep{t['test_rep']}: ff={ff:.4f}, short-read genes {len(y)}, candidates {len(cand)}", flush=True)
    with Pool(4, initializer=_init_prep, initargs=(mats, y, test_z, truth_z, ff, y_alt)) as p:
        rows = p.map(_prep_gene, cand, chunksize=20)
    rows = [r for r in rows if r["rank_B"] == r["T"]]
    print(f"  with full-rank long-read matrix: {len(rows)}", flush=True)
    # K
    ktab = pd.read_csv(os.path.join(ROOT, "results/rankings/miniquant_code/ensembl91_kvalues_gene.tsv.gz"), sep="\t",
                       usecols=["Gene", "SR_generalized_condition_number"]).set_index("Gene")["SR_generalized_condition_number"]
    sp = pd.read_csv(os.path.join(WORK, "spk/spike_in.tsv"), sep="\t")
    spike_tab = {(r.spike_in, r.tx_name): r.conc for r in sp.itertuples()}
    mix = t.get("sequin_mix")
    models = pickle.load(open(os.path.join(WORK, "models.pkl"), "rb"))
    iso = {m["gid"]: m["isos"] for m in models["models"]}
    for r in rows:
        gid = r["gid"]
        r["is_spike"] = bool(re.match(r"R[12]_", gid))
        r["K"] = float(code_free_K(iso[gid])) if r["is_spike"] else float(ktab.get(gid, np.nan))
        r["theta_known"] = known_truth(gid, r["tids"], spike_tab, mix) if (r["is_spike"] and mix) else None
    out = dict(test=t, ff=ff, genes=rows)
    os.makedirs(os.path.join(WORK, "exp"), exist_ok=True)
    path = os.path.join(WORK, "exp", f"prep_{ti}.pkl")
    pickle.dump(out, open(path + ".tmp", "wb"), protocol=4)
    os.replace(path + ".tmp", path)
    print("saved", path, len(rows), flush=True)


# ---------------------------------------------------------------------------------------------------------------
# run: designs, panels, replicate loop

R = {}   # run-time globals (set by init_run)


def _design_gene(i):
    g = R["genes"][i]
    d = gene_design(g["A"], g["eff"], g["B_est"], R["theta_d"][i], max(R["nS_d"][i], 1.0), CFG["prior_a"])
    return d["c"], d["m"], d["R0"], d["delta1"]


def _init_design(genes, theta_d, nS_d):
    R.update(genes=genes, theta_d=theta_d, nS_d=nS_d)


def make_design(genes, thetas, nS, rho, K, pool):
    R.update(genes=genes, theta_d=thetas, nS_d=nS)
    with Pool(4, initializer=_init_design, initargs=(genes, thetas, nS)) as p:
        res = p.map(_design_gene, range(len(genes)), chunksize=20)
    C, M = P.pack_curves([r[0] for r in res], [r[1] for r in res])
    return P.Design(K=K, rho=rho, cap=np.ones(len(genes)), R0=np.array([r[2] for r in res]), c=C, m=M,
                    delta1=np.array([r[3] for r in res]))


def errs(g, th_hat, th_true):
    sq = float(((th_hat - th_true) ** 2).sum())
    eff = g["eff"]
    wre = float(np.abs((eff @ th_true) * th_hat / (eff @ th_hat) - th_true).sum())
    return sq, wre


def draw_reads(zs, S, N, rng, n_bg=0):
    """N reads without replacement from the pooled test reads of genes S (natural proportions). zs: list of class-count
    vectors per universe gene. Returns (list of (gene index, class counts), reads_taken, reads_in_pool).
    n_bg > 0: first n_bg off-target reads are drawn from all universe genes (natural proportions); the on-target
    draw then uses the reads that are left, and both sets of reads are returned together."""
    S = np.asarray(S, int)
    bg_out = {}
    if n_bg and n_bg >= 1:
        allg = np.arange(len(zs))
        n_all = np.array([int(z.sum()) for z in zs], np.int64)
        mb = rng.multivariate_hypergeometric(n_all, int(round(n_bg)))
        zs = list(zs)
        for i in np.nonzero(mb)[0]:
            zb = rng.multivariate_hypergeometric(zs[i].astype(np.int64), int(mb[i])).astype(float)
            bg_out[int(i)] = zb
            zs[i] = zs[i] - zb
    n = np.array([int(zs[i].sum()) for i in S], np.int64)
    tot = int(n.sum())
    out = {}
    taken = 0
    if tot > 0 and N >= 1:
        m = n if tot <= N else rng.multivariate_hypergeometric(n, int(round(N)))
        for j, i in enumerate(S):
            if m[j] <= 0:
                continue
            if m[j] == n[j]:
                out[int(i)] = zs[i].copy()
            else:
                out[int(i)] = rng.multivariate_hypergeometric(zs[i].astype(np.int64), int(m[j])).astype(float)
        taken = int(m.sum())
    for i, zb in bg_out.items():
        out[i] = out[i] + zb if i in out else zb
    return sorted(out.items()), taken, tot


def run_policy_cell(S, N, rng, errs_base, errs_base_wre, n_bg=0):
    """Estimate the genes that receive reads and return per-gene error arrays (copy of the no-long-read baseline)."""
    genes = R["genes"]
    a = CFG["prior_a"]
    tol, maxit = CFG["estimator"]["tol"], CFG["estimator"]["maxit"]
    sq, wre = errs_base.copy(), errs_base_wre.copy()
    known = {}
    got, taken, pool = draw_reads(R["z_test"], S, N, rng, n_bg)
    for i, z in got:
        g = genes[i]
        th = estimate_gene(g["A"], g["eff"], g["B_est"], g["y"], z, a, g["theta_short"], maxit, tol)[0]
        sq[i], wre[i] = errs(g, th, g["theta_truth"])
        if g["theta_known"] is not None:
            known[i] = errs(g, th, g["theta_known"])[0]
    return sq.astype(np.float32), wre.astype(np.float32), known, taken, pool, len(got)


def get_cfg(variant):
    """Main settings, or the main settings overridden by CFG['variants'][variant]."""
    c = dict(CFG)
    if variant and variant != "main":
        c.update(CFG["variants"][variant])
    return c


def init_run(ti, variant="main"):
    prep = pickle.load(open(os.path.join(WORK, "exp", f"prep_{ti}.pkl"), "rb"))
    genes = prep["genes"]
    vc = get_cfg(variant)
    R.update(genes=genes, ti=ti, ff=prep["ff"], vc=vc, variant=variant)
    if vc.get("ff_est"):  # the estimator and the design use a different full-length share than the truth
        for g in genes:
            g["B_est"] = combine_long(g["Bf"], g["Bt"], vc["ff_est"])
    else:
        for g in genes:
            g["B_est"] = g["B"]
    R["z_test"] = [g["z_test"] for g in genes]
    R["pool_n"] = np.array([g["z_test"].sum() for g in genes])


def baseline(genes):
    sq = np.zeros(len(genes))
    wre = np.zeros(len(genes))
    for i, g in enumerate(genes):
        sq[i], wre[i] = errs(g, g["theta_short"], g["theta_truth"])
    return sq, wre


def panels_for(ti, variant="main"):
    """Deterministic panels (all policies except uniform) for every (k, B)."""
    vc = R["vc"]
    path = os.path.join(WORK, "exp", f"panels_{ti}_{variant}.pkl")
    if os.path.exists(path):
        cached = pickle.load(open(path, "rb"))
        if all((p, k, B) in cached for p in vc["policies"] if p not in ("none", "uniform")
               for k in vc["panel_sizes"] for B in vc["budgets"]):
            return cached
    genes = R["genes"]
    eta = vc["on_target_fraction"]
    K = np.array([g["K"] for g in genes])
    # the K-value is undefined for a few genes: they rank last
    K = np.where(np.isfinite(K), K, -np.inf)
    if vc.get("design_alt"):
        # design inputs from another Illumina replicate of the same line (expression and usage noise at design time)
        th_d, nS, mol = [], [], []
        for g in genes:
            ya = g["y_alt"] if g["y_alt"] is not None else np.zeros_like(g["y"])
            n = max(float(ya.sum()), 1.0)
            th = estimate_gene(g["A"], g["eff"], g["B_est"], ya, None, CFG["prior_a"], None,
                               CFG["estimator"]["maxit"], CFG["estimator"]["tol"])[0] if ya.sum() > 0 else g["theta_short"]
            th_d.append(th)
            nS.append(n)
            mol.append(float(ya.sum()) / (g["eff"] @ th) if ya.sum() > 0 else 1e-9)
        nS, mol = np.array(nS), np.array(mol)
    else:
        th_d = [g["theta_short"] for g in genes]
        nS = np.array([g["nS"] for g in genes])
        mol = np.array([g["nS"] / (g["eff"] @ g["theta_short"]) for g in genes])
    rho_d = mol / mol.sum()
    d_obs = make_design(genes, th_d, nS, rho_d, K, None)
    rho_true = R["pool_n"] / R["pool_n"].sum()
    d_or = make_design(genes, [g["theta_truth"] for g in genes], np.array([g["nS"] for g in genes]), rho_true, K, None)
    out = {}
    for B in vc["budgets"]:
        for k in vc["panel_sizes"]:
            t0 = time.time()
            out[("K", k, B)] = P.pol_K(d_obs, k)
            out[("K_expr50", k, B)] = P.pol_K_expr(d_obs, k, CFG["K_expr_quantile"])
            out[("expr", k, B)] = P.pol_expr(d_obs, k)
            out[("invvar", k, B)] = P.pol_invvar(d_obs, k)
            out[("voi_first", k, B)] = P.pol_voi_first(d_obs, k)
            vcc = CFG["voi_capacity"]
            out[("voi_capacity", k, B)] = P.voi_capacity(d_obs, k, eta * B, vcc["delta"], vcc["polish"])
            out[("oracle", k, B)] = P.voi_capacity(d_or, k, eta * B, vcc["delta"], vcc["polish"])
            # added on 2026-12-11: fewest short reads, and variance at the grid's panel size
            out[("lowdepth", k, B)] = P._topk(-nS, k)
            out[("invvar_gridsize", k, B)] = P.pol_invvar(d_obs, len(out[("voi_capacity", k, B)]))
            print(f"  panels k={k} B={B} {time.time() - t0:.1f}s", flush=True)
    out["design"] = dict(R0=d_obs.R0, delta1=d_obs.delta1, rho=rho_d, K=K)
    pickle.dump(out, open(path + ".tmp", "wb"))
    os.replace(path + ".tmp", path)
    return out


def run_rep(args):
    ti, r, path = args
    if os.path.exists(path):
        return path
    t0 = time.time()
    genes = R["genes"]
    pans = R["panels"]
    seeds = CFG["seeds"]
    vc = R["vc"]
    eta = vc["on_target_fraction"]
    pol = vc["policies"]
    sq0, wre0 = R["base"]
    out = dict(rep=r, sq={}, wre={}, known={}, info={}, panel={})
    out["sq"]["short"], out["wre"]["short"] = sq0.astype(np.float32), wre0.astype(np.float32)
    allS = np.arange(len(genes))
    for bi, B in enumerate(vc["budgets"]):
        for ki, k in enumerate(vc["panel_sizes"]):
            for pi, name in enumerate(pol):
                if R.get("only") and name not in R["only"]:
                    continue
                if name == "none":
                    if ki > 0:
                        continue
                    S, kk = allS, 0
                elif name == "uniform":
                    rng_p = np.random.default_rng([seeds["policy"], r, ki, 3])
                    S, kk = np.sort(rng_p.choice(len(genes), size=k, replace=False)), k
                else:
                    S, kk = pans[(name, k, B)], k
                rng = np.random.default_rng([seeds["reads"], r, bi, ki, pi])
                sq, wre, known, taken, pool, ng = run_policy_cell(S, eta * B, rng, sq0, wre0, (1 - eta) * B)
                key = (name, kk, B)
                out["sq"][key], out["wre"][key], out["known"][key] = sq, wre, known
                out["info"][key] = dict(taken=taken, pool=pool, genes_with_reads=ng)
                out["panel"][key] = np.asarray(S, np.int32)
    out["secs"] = time.time() - t0
    pickle.dump(out, open(path + ".tmp", "wb"))
    os.replace(path + ".tmp", path)
    return path


def _init_rep(ti, variant, only=None):
    init_run(ti, variant)
    R["only"] = only
    R["panels"] = pickle.load(open(os.path.join(WORK, "exp", f"panels_{ti}_{variant}.pkl"), "rb"))
    R["base"] = baseline(R["genes"])


def run(ti, workers, reps=None, variant="main", only=None, tag=None):
    """only: run a subset of the policies (read seeds keep the index of each policy in the full list); the shards
    then go to reps_{ti}[_{variant}]_{tag} so that they never mix with full runs."""
    init_run(ti, variant)
    panels_for(ti, variant)
    n = reps or R["vc"]["replicates"]
    d = os.path.join(WORK, "exp", f"reps_{ti}" + ("" if variant == "main" else f"_{variant}") + (f"_{tag}" if tag else ""))
    os.makedirs(d, exist_ok=True)
    jobs = [(ti, r, os.path.join(d, f"rep_{r:03d}.pkl")) for r in range(n)]
    with Pool(workers, initializer=_init_rep, initargs=(ti, variant, only)) as p:
        for k, path in enumerate(p.imap_unordered(run_rep, jobs)):
            print(k + 1, "/", n, path, flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["prep", "run"])
    ap.add_argument("--test", type=int, required=True)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--reps", type=int, default=None)
    ap.add_argument("--variant", default="main")
    ap.add_argument("--only", default=None, help="comma-separated subset of the policies")
    ap.add_argument("--tag", default=None, help="suffix of the shard directory (required with --only)")
    a = ap.parse_args()
    if a.cmd == "prep":
        prep(a.test)
    else:
        only = a.only.split(",") if a.only else None
        if only and not a.tag:
            raise SystemExit("--only needs --tag")
        run(a.test, a.workers, a.reps, a.variant, only, a.tag)
