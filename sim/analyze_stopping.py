"""Apply the stopping rules to the stored replay arrays and write tables to results/stopping/.

  python sim/analyze_stopping.py --run DIR/stopping --out results/stopping

Rules (sim/stopping_config.json): batch_fisher, derivative_fisher, derivative_hybrid, plan_from_pilot, pilot_only,
run_to_end. Comparators: Fisher-form oracle stop (true curves and shares), hindsight-best grid stop (realised error), best
fixed depth (chosen over the other replicates, and in sample). Two losses:
  Fisher loss  F(N) = R_S(N) + lam N with the Fisher form at the true usage (the object of S5.2 to S5.6),
  realised loss L(N) = squared usage error summed over panel genes at the MAP estimate + lam N (one replicate's data).
"""
import argparse
import glob
import json
import os
import pickle
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

from voilr import stopping as ST  # noqa: E402

RULES = ["batch_fisher", "derivative_fisher", "derivative_hybrid", "plan_from_pilot", "pilot_only", "run_to_end",
         "fixed_best_loo", "fixed_best_insample"]


def ci(x):
    x = np.asarray(x, float)
    n = len(x)
    m = x.mean()
    if n < 2:
        return m, np.nan, np.nan
    h = stats.t.ppf(0.975, n - 1) * x.std(ddof=1) / np.sqrt(n)
    return m, m - h, m + h


def stop_index(rule, p, lam):
    N = p["grid"].astype(float)
    J = len(N)
    if rule == "batch_fisher":
        for j in range(J - 1):
            if p["RShat"][j, j] - p["RShat"][j, j + 1] < lam * (N[j + 1] - N[j]):
                return j
        return J - 1
    if rule in ("derivative_fisher", "derivative_hybrid"):
        d = p["DSd"] if rule == "derivative_fisher" else p["DSh"]
        for j in range(J):
            if d[j] < lam:
                return j
        return J - 1
    if rule == "pilot_only":
        return 0
    if rule == "run_to_end":
        return J - 1
    raise ValueError(rule)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    reps = [pickle.load(open(f, "rb")) for f in sorted(glob.glob(os.path.join(a.run, "rep_*.pkl")))]
    cfg = json.load(open(os.path.join(a.run, "config_used.json")))
    sc = cfg["stopping_config"]
    lamd = cfg["lambda_file"]["lambda"]
    rows, brows, frows, crows = [], [], [], []
    for k in sc["panel_sizes"]:
        ks = str(k)
        for t in sc["target_reads_per_panel_gene"]:
            ts = str(t)
            lam = lamd[ks][ts]["lam"]
            R = len(reps)
            P = [r["panels"][k] for r in reps]
            grid = P[0]["grid"].astype(float)
            J = len(grid)
            # per-replicate losses on the grid
            Fg = np.array([p["RStrue"] + lam * grid for p in P])           # Fisher loss on grid, R x J
            Lg = np.array([p["err"] + lam * grid for p in P])              # realised loss on grid
            Nstar = np.array([p["extra"][ts]["N_star"] for p in P])
            Fstar = np.array([ST.objective(p["Ct"], p["Mt"], p["s_true"], p["extra"][ts]["N_star"], lam) for p in P])
            Lstar = np.array([p["extra"][ts]["err_star"] + lam * p["extra"][ts]["N_star"] for p in P])
            Lhind = Lg.min(1)
            Fgrid_or = Fg.min(1)
            jgrid_or = Fg.argmin(1)
            crows.append(dict(k=k, target=t, lam=lam, n_reps=R, N_star_calibration=lamd[ks][ts]["N_star"],
                              N_star_mean=Nstar.mean(), N_star_min=Nstar.min(), N_star_max=Nstar.max(),
                              frac_oracle_zero=float((Nstar == 0).mean()), pilot_reads=float(grid[0]),
                              frac_oracle_below_pilot=float((Nstar < grid[0]).mean())))
            # fixed depth baselines on the grid
            jfix_in_L = int(Lg.mean(0).argmin())
            jfix_in_F = int(Fg.mean(0).argmin())
            res = {}
            for rule in RULES:
                Nh, Fh, Lh, js = np.zeros(R), np.zeros(R), np.zeros(R), np.zeros(R, int)
                for i, p in enumerate(P):
                    if rule == "plan_from_pilot":
                        e = p["extra"][ts]
                        if e["N_plan"] <= grid[0]:
                            # the pilot batch is already spent: the run cannot stop below it
                            Nh[i], Fh[i], Lh[i], js[i] = grid[0], Fg[i, 0], Lg[i, 0], 0
                        else:
                            Nh[i] = e["N_plan"]
                            Fh[i] = ST.objective(p["Ct"], p["Mt"], p["s_true"], e["N_plan"], lam)
                            Lh[i] = e["err_plan"] + lam * e["N_plan"]
                            js[i] = -1
                    else:
                        if rule == "fixed_best_loo":
                            j = int(np.delete(Lg, i, 0).mean(0).argmin())
                        elif rule == "fixed_best_insample":
                            j = jfix_in_L
                        else:
                            j = stop_index(rule, p, lam)
                        js[i] = j
                        Nh[i], Fh[i], Lh[i] = grid[j], Fg[i, j], Lg[i, j]
                res[rule] = dict(N=Nh, F=Fh, L=Lh, j=js)
                relF = (Fh - Fstar) / Fstar
                relL = (Lh - Lstar) / Lstar
                dfix = Lh - np.array([Lg[i, jfix_in_L] for i in range(R)])
                rows.append(dict(
                    k=k, target=t, lam=lam, rule=rule, n_reps=R,
                    N_over_Nstar_median=float(np.median(Nh / np.maximum(Nstar, 1))),
                    N_mean=float(Nh.mean()),
                    fisher_regret_mean=float((Fh - Fstar).mean()), fisher_rel_mean=ci(relF)[0], fisher_rel_lo=ci(relF)[1],
                    fisher_rel_hi=ci(relF)[2], fisher_rel_median=float(np.median(relF)), fisher_rel_p90=float(np.quantile(relF, .9)),
                    real_loss_mean=float(Lh.mean()), real_rel_vs_oracle_mean=ci(relL)[0], real_rel_vs_oracle_lo=ci(relL)[1],
                    real_rel_vs_oracle_hi=ci(relL)[2],
                    real_regret_vs_hindsight_mean=float((Lh - Lhind).mean()),
                    real_diff_vs_fixed_insample_mean=ci(dfix)[0], real_diff_vs_fixed_insample_lo=ci(dfix)[1],
                    real_diff_vs_fixed_insample_hi=ci(dfix)[2],
                    frac_at_pilot=float((Nh <= grid[0]).mean()), frac_at_end=float((Nh >= grid[-1]).mean()),
                    frac_exact_value_genes=float(np.mean([p["frac_exact"][js[i]] if js[i] >= 0 else p["frac_exact"][0]
                                                         for i, p in enumerate(P)]))))
            rows.append(dict(k=k, target=t, lam=lam, rule="fisher_oracle_stop", n_reps=R, N_mean=float(Nstar.mean()),
                             real_loss_mean=float(Lstar.mean()), real_rel_vs_oracle_mean=0.0,
                             real_regret_vs_hindsight_mean=float((Lstar - Lhind).mean())))
            rows.append(dict(k=k, target=t, lam=lam, rule="fisher_oracle_grid", n_reps=R, N_mean=float(grid[jgrid_or].mean()),
                             N_over_Nstar_median=float(np.median(grid[jgrid_or] / np.maximum(Nstar, 1))),
                             fisher_rel_mean=ci((Fgrid_or - Fstar) / Fstar)[0], fisher_rel_lo=ci((Fgrid_or - Fstar) / Fstar)[1],
                             fisher_rel_hi=ci((Fgrid_or - Fstar) / Fstar)[2],
                             fisher_rel_median=float(np.median((Fgrid_or - Fstar) / Fstar)),
                             real_loss_mean=float(Lg[np.arange(R), jgrid_or].mean()),
                             real_rel_vs_oracle_mean=float(((Lg[np.arange(R), jgrid_or] - Lstar) / Lstar).mean())))
            rows.append(dict(k=k, target=t, lam=lam, rule="hindsight_best_grid", n_reps=R, N_mean=float(grid[Lg.argmin(1)].mean()),
                             real_loss_mean=float(Lhind.mean()), real_rel_vs_oracle_mean=float(((Lhind - Lstar) / Lstar).mean()),
                             real_regret_vs_hindsight_mean=0.0))
            frows.append(dict(k=k, target=t, lam=lam, best_fixed_N_realised=float(grid[jfix_in_L]),
                              best_fixed_N_fisher=float(grid[jfix_in_F]), N_star_mean=float(Nstar.mean()),
                              fixed_realised_fisher_rel=float(((Fg[:, jfix_in_L] - Fstar) / Fstar).mean()),
                              fixed_fisher_fisher_rel=float(((Fg[:, jfix_in_F] - Fstar) / Fstar).mean())))
            # regret bounds
            # (1) planned stop, S5.5 at the true curves
            reg, b1, b2, etas = [], [], [], []
            for i, p in enumerate(P):
                e = p["extra"][ts]
                if e["N_plan"] <= 0 or Nstar[i] <= 0:
                    continue
                b_1, b_2, eta = ST.bound_s55(p["Ct"], p["Mt"], p["s_true"], lam, e["N_plan"], Nstar[i])
                reg.append(ST.objective(p["Ct"], p["Mt"], p["s_true"], e["N_plan"], lam) - Fstar[i])
                b1.append(b_1)
                b2.append(b_2)
                etas.append(eta)
            if reg:
                reg, b1, b2, etas = map(np.array, (reg, b1, b2, etas))
                brows.append(dict(k=k, target=t, lam=lam, rule="plan_from_pilot", bound="S5.5 second order",
                                  n_cover=len(reg), frac_holds=float((reg <= b1 * (1 + 1e-9) + 1e-12).mean()),
                                  frac_holds_eta_form=float((reg <= b2 * (1 + 1e-9) + 1e-12).mean()),
                                  regret_mean=float(reg.mean()), bound_mean=float(b1.mean()),
                                  bound_eta_form_mean=float(b2.mean()), ratio_median=float(np.median(reg / np.maximum(b1, 1e-300))),
                                  eta_median=float(np.median(etas)), eta_max=float(etas.max())))
            # (2) sequential batch rule, S5.4(c): first-order bound with the realised sandwich, against the grid oracle
            reg, bd, cover = [], [], 0
            for i, p in enumerate(P):
                j = res["batch_fisher"]["j"][i]
                jo = jgrid_or[i]
                if j <= jo:
                    dec = j
                    sel = np.arange(j, J)
                else:
                    if j == 0:
                        continue
                    dec = j - 1
                    sel = np.arange(0, j + 1)
                ratio = p["RShat"][dec, sel] / p["RStrue"][sel]
                aa, bb = min(1.0, ratio.min()), max(1.0, ratio.max())
                reg.append(Fg[i, j] - Fgrid_or[i])
                bd.append((1 - aa) * p["RStrue"][j] + (bb - 1) * p["RStrue"][jo])
            if reg:
                reg, bd = np.array(reg), np.array(bd)
                brows.append(dict(k=k, target=t, lam=lam, rule="batch_fisher", bound="S5.4(c) first order, grid oracle",
                                  n_cover=len(reg), frac_holds=float((reg <= bd * (1 + 1e-9) + 1e-12).mean()),
                                  frac_holds_eta_form=np.nan, regret_mean=float(reg.mean()), bound_mean=float(bd.mean()),
                                  bound_eta_form_mean=np.nan, ratio_median=float(np.median(reg / np.maximum(bd, 1e-300))),
                                  eta_median=np.nan, eta_max=np.nan))
    pd.DataFrame(rows).to_csv(os.path.join(a.out, "regret_by_rule.tsv"), sep="\t", index=False)
    pd.DataFrame(brows).to_csv(os.path.join(a.out, "bound_check.tsv"), sep="\t", index=False)
    pd.DataFrame(frows).to_csv(os.path.join(a.out, "fixed_depth.tsv"), sep="\t", index=False)
    pd.DataFrame(crows).to_csv(os.path.join(a.out, "calibration.tsv"), sep="\t", index=False)
    json.dump(dict(n_reps=len(reps), secs_mean=float(np.mean([r["secs"] for r in reps]))),
              open(os.path.join(a.out, "run_info.json"), "w"))


if __name__ == "__main__":
    main()
