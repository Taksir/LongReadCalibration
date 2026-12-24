"""Compute lambda*c for the stopping replay from the true design only (no replicate data).

  python sim/stopping_calibrate.py --universe DIR/universe.pkl --out sim/stopping_lambda.json
For each panel size k and each target t: the oracle panel (voi_capacity on the Design built from the true usage and
depth, as policy `oracle` of the main run) gives shares s_g = w_g / W(S). lam is the share-weighted marginal value at
N = t k on-target reads, so the Fisher-form oracle stop on that panel is exactly t k reads.
"""
import argparse
import json
import os
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.join(ROOT, "sim"))
import numpy as np  # noqa: E402

import run_sim as RS  # noqa: E402
from voilr import policies as P  # noqa: E402
from voilr import stopping as ST  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--universe", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    sc = json.load(open(os.path.join(ROOT, "sim", "stopping_config.json")))
    cfg = RS.load_config(sc["variant"])
    RS.init(a.universe, cfg)
    G = RS.META["G"]
    eta = cfg["capture"]["on_target_fraction"]
    B = int(round(sc["panel_reference_budget_per_gene"] * G))
    th = [g["theta"] for g in RS.UNI]
    nS = np.array([g["nS"] for g in RS.UNI])
    d = RS.design_arrays(th, nS, RS.META["rho_true"], RS.META["cap_true"], RS.META["K"], cfg["prior_a"])
    w = RS.META["cap_true"] * RS.META["rho_true"]
    out = {"budget_reads": B, "G": G, "lambda": {}}
    for k in sc["panel_sizes"]:
        S = np.asarray(P.voi_capacity(d, k, eta * B, cfg["voi_capacity"]["delta"], cfg["voi_capacity"]["polish"]), int)
        share = w[S] / w[S].sum()
        C, M = d.c[S], d.m[S]
        out["lambda"][str(k)] = {}
        for t in sc["target_reads_per_panel_gene"]:
            lam = ST.run_delta(C, M, share, float(t * k))
            Nst = ST.solve_stop(C, M, share, lam)
            out["lambda"][str(k)][str(t)] = dict(lam=lam, N_star=Nst, R_at_star=ST.run_risk(C, M, share, Nst),
                                                 R0=ST.run_risk(C, M, share, 0.0))
            print(k, t, lam, Nst)
    json.dump(out, open(a.out, "w"), indent=1)


if __name__ == "__main__":
    main()
