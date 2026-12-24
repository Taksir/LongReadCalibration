"""Check of the ranking model values: does the predicted Fisher-form risk reduction of a gene match the simulated one?

  python sim/model_check.py --universe DIR/universe.pkl --out results/sim/model_check.tsv [--workers 4]

For every gene of the universe, at the plug-in truth (Rep3 usage, real short-read depth): predicted R(0) - R(n) for
n long reads from voilr.design (prior and long-read model as in the main run), against the simulated reduction of the
mean squared error of the joint MAP estimator. Replicates share the short reads between n = 0 and the n > 0 arms and
nest the long reads (paired). Restartable: finished gene chunks are kept in DIR/model_check_chunks.
"""
import argparse
import json
import os
import pickle
import sys
from multiprocessing import Pool

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
from voilr.design import combine_long, gene_design  # noqa: E402
from voilr.estimate import estimate_gene  # noqa: E402

CFG = json.load(open(os.path.join(ROOT, "sim", "config.json")))
RAW = None


def init(path):
    global RAW
    RAW = pickle.load(open(path, "rb"))


def one_gene(gi):
    u = RAW[gi]
    mc = CFG["model_check"]
    a = CFG["prior_a"]
    ff = CFG["long_reads"]["full_length_share"]
    th = u["theta_rep3"]
    eff, A = u["eff"], u["A"]
    B = combine_long(u["Bf"], u["Bt"], ff)
    nS = u["nS_rep3"]
    des = gene_design(A, eff, B, th, nS, a)
    grid = mc["n_grid"]
    pred = [float((des["c"] / (1 + n * des["m"])).sum()) for n in grid]
    phi = th * eff / (eff @ th)
    pS = A @ phi
    pL = B @ th
    cdf = np.cumsum(pL / pL.sum())
    R = mc["replicates"]
    e0 = np.zeros(R)
    en = np.zeros((R, len(grid)))
    for r in range(R):
        rng = np.random.default_rng([mc["seed"], gi, r])
        y = rng.multinomial(int(round(nS)), pS / pS.sum()).astype(float)
        t0 = estimate_gene(A, eff, B, y, None, a, th)[0]
        e0[r] = ((t0 - th) ** 2).sum()
        uu = rng.random(int(max(grid)))
        idx = np.minimum(np.searchsorted(cdf, uu, side="right"), len(cdf) - 1)
        for q, n in enumerate(grid):
            z = np.bincount(idx[:n], minlength=len(cdf)).astype(float)
            tn = estimate_gene(A, eff, B, y, z, a, t0)[0]
            en[r, q] = ((tn - th) ** 2).sum()
    row = dict(gene_id=u["gene_id"], T=u["T"], nS=nS, rank_A=u["rank_A"], sdr=des["sdr"], R0_pred=des["R0"],
               delta1_pred=des["delta1"], mse0=e0.mean(), mse0_se=e0.std(ddof=1) / np.sqrt(R))
    for q, n in enumerate(grid):
        gain = e0 - en[:, q]
        row[f"Rn{n}_pred"] = pred[q]
        row[f"gain{n}_pred"] = des["R0"] - pred[q]
        row[f"mse{n}"] = en[:, q].mean()
        row[f"gain{n}_sim"] = gain.mean()
        row[f"gain{n}_sim_se"] = gain.std(ddof=1) / np.sqrt(R)
    return row


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--universe", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    chunks = os.path.join(os.path.dirname(a.universe), "model_check_chunks")
    os.makedirs(chunks, exist_ok=True)
    raw = pickle.load(open(a.universe, "rb"))
    n = len(raw)
    size = 50
    jobs = [(c, list(range(c * size, min(n, (c + 1) * size)))) for c in range((n + size - 1) // size)]
    with Pool(a.workers, initializer=init, initargs=(a.universe,)) as p:
        for c, idx in jobs:
            path = os.path.join(chunks, f"chunk_{c:04d}.pkl")
            if os.path.exists(path):
                continue
            rows = p.map(one_gene, idx)
            pickle.dump(rows, open(path + ".tmp", "wb"))
            os.replace(path + ".tmp", path)
            print("chunk", c, flush=True)
    rows = []
    for c, _ in jobs:
        rows += pickle.load(open(os.path.join(chunks, f"chunk_{c:04d}.pkl"), "rb"))
    pd.DataFrame(rows).to_csv(a.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
