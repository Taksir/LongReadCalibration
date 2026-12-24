"""Outside test on the eight LongBench cancer cell lines. Rules and pass criteria: heldout/LONGBENCH.md.

  python -m heldout.longbench --reference          # SG-NEx side: results/heldout/reference_salmon.tsv.gz
  python -m heldout.longbench --models             # transcript groups of GENCODE v44 (needs the K table)
  python -m heldout.longbench --download           # count matrices, md5 against data_manifest.tsv
  python -m heldout.longbench --line H1975         # one line -> checkpoint in SGNEX_WORK/lb
  python -m heldout.longbench --collect            # -> results/heldout/longbench_*.tsv

The data are published transcript counts: Salmon for Illumina, Oarfish for ONT PCR cDNA, ONT direct RNA and PacBio. The
learned bias comes from the three SG-NEx training lines, with Salmon as the short-read tool.
"""
import argparse
import gzip
import hashlib
import json
import os
import pickle
import subprocess
import sys
import urllib.request

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import rankdata  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path[:0] = [os.path.join(ROOT, "src"), ROOT]
from voilr.bias import bias_value, capacity_panel  # noqa: E402
from voilr.gtf import read_gtf_exons  # noqa: E402
from voilr.policies import _topk  # noqa: E402

CFG = json.load(open(os.path.join(HERE, "longbench.json")))
WORK = os.path.join(os.environ.get("SGNEX_WORK", "/tmp/work"), "lb")
OUT = os.path.join(ROOT, "results", "heldout")
REFERENCE = os.path.join(OUT, "reference_salmon.tsv.gz")
KTABLE = os.path.join(ROOT, "results", "rankings", "miniquant_code", "gencode_v44_kvalues_gene.tsv.gz")
LONG = ["ont", "dRNA", "pb"]
NAMES = {"ont": "ONT_cDNA", "dRNA": "ONT_direct_RNA", "pb": "PacBio"}
RULES = ["K", "K_expr50", "expr", "lowdepth"]


def rows_sq(x, start):
    """Sum of squares per gene of a per-transcript vector (genes are consecutive blocks)."""
    return np.add.reduceat(x ** 2, start)


def share(x, start, size):
    """Per-gene shares; genes with a zero sum give zeros."""
    s = np.repeat(np.add.reduceat(x, start), size)
    return np.divide(x, s, out=np.zeros(len(x)), where=s > 0)


# ---------------------------------------------------------------------------------------------------------------
# learned quantities from SG-NEx

def make_reference():
    from heldout.other_tools import training_usage
    rows = []
    for gid, recs in sorted(training_usage().items()):
        use = [r for r in recs if r["short_Salmon"] is not None]
        if not use:
            continue
        tids = use[0]["tids"]
        lo, sh = (np.array([pd.Series(r[k], r["tids"]).reindex(tids).values for r in use]) for k in ("long", "short_Salmon"))
        b = ((lo - sh) ** 2).sum(1).mean()
        rows += [(gid, t, len(use), b, d, m) for t, d, m in zip(tids, (lo - sh).mean(0), lo.mean(0))]
    df = pd.DataFrame(rows, columns=["gene", "transcript", "lines", "bias", "delta", "long"])
    df.to_csv(REFERENCE, sep="\t", index=False, float_format="%.6g", compression={"method": "gzip", "mtime": 0})
    print("reference", df.gene.nunique(), "genes", len(df), "transcripts")


# ---------------------------------------------------------------------------------------------------------------
# annotation

def strip(x):
    return x if x.endswith("_PAR_Y") else x.split(".")[0]


def make_models(gtf, ktable=KTABLE, reference=REFERENCE):
    """One row per group of transcripts with identical exons, genes in blocks, with K and the SG-NEx quantities."""
    ref = pd.read_csv(reference, sep="\t").set_index("transcript")
    bias = ref.drop_duplicates("gene").set_index("gene").bias
    k = pd.read_csv(ktable, sep="\t", usecols=["Gene", "SR_generalized_condition_number"]).set_index("Gene").iloc[:, 0]
    group, rows = {}, []
    for gid, g in read_gtf_exons(gtf, min_isoforms=2).items():
        if gid.endswith("_PAR_Y"):
            continue
        same = {}
        for t, exons in g["isoforms"].items():
            same.setdefault(tuple(exons), []).append(strip(t))
        if len(same) < 2:
            continue
        base = strip(gid)
        for ts in same.values():
            known = [t for t in ts if t in ref.index and ref.at[t, "gene"] == base]
            for t in ts:
                group[t] = len(rows)
            rows.append(dict(gene=base, transcripts=",".join(ts), shared=bool(known), K=k.get(gid, np.nan),
                             bias=bias.get(base, np.nan), delta=sum(ref.at[t, "delta"] for t in known),
                             long=sum(ref.at[t, "long"] for t in known)))
    m = pd.DataFrame(rows)
    assert m.gene.ne(m.gene.shift()).sum() == m.gene.nunique(), "genes are not in blocks"
    return m, group


# ---------------------------------------------------------------------------------------------------------------
# counts

def manifest():
    m = pd.read_csv(os.path.join(ROOT, "data_manifest.tsv"), sep="\t", dtype=str).set_index("id")
    return m[m.index.str.startswith("longbench_")]


def download():
    os.makedirs(os.path.join(WORK, "raw"), exist_ok=True)
    for i, r in manifest().iterrows():
        path = os.path.join(WORK, "raw", i + ".tsv.gz")
        if not os.path.exists(path):
            urllib.request.urlretrieve(r.url, path + ".part")
            os.replace(path + ".part", path)
        md5 = hashlib.md5(open(path, "rb").read()).hexdigest()
        assert md5 == r.checksum and os.path.getsize(path) == int(r.size_bytes), i
    print("files checked", len(manifest()))


def load_counts(path, group, n):
    """Counts per transcript group: reads, and TPM for Salmon. Reports the rows that match the annotation."""
    with gzip.open(path, "rt") as f:
        t = pd.read_csv(f, sep="\t")
    name, reads = ("Name", "NumReads") if "NumReads" in t.columns else ("tname", "num_reads")
    first = t[name].astype(str).str.split("|").str[0]
    ids = first.map(strip)
    human = first.str.startswith("ENST")
    at = ids.map(group)
    hit = at.notna()
    out = {}
    for col, key in ((reads, "reads"), ("TPM", "tpm")):
        if col in t.columns:
            out[key] = np.bincount(at[hit].astype(int), weights=t.loc[hit, col].astype(float), minlength=n)
    info = dict(rows=len(t), human_rows=int(human.sum()), matched_rows=int(hit.sum()), all_reads=float(t[reads].sum()),
                human_reads=float(t.loc[human, reads].sum()), matched_reads=float(t.loc[hit, reads].sum()))
    sirv = first.str.extract(r"^SIRV([1-7])(\d{2})$")
    s = t.loc[sirv[0].notna()].assign(gene="SIRV" + sirv[0], tx=first, reads=t[reads],
                                      amount=t["TPM"] if "TPM" in t.columns else t[reads])
    return out, info, s[["gene", "tx", "reads", "amount"]]


# ---------------------------------------------------------------------------------------------------------------
# one line

def boot_mean(d, rng):
    d = d[np.isfinite(d)]
    n, done, m = len(d), 0, []
    while done < CFG["bootstrap"]:
        k = min(200, CFG["bootstrap"] - done)
        m.append(d[rng.integers(0, n, (k, n))].mean(1))
        done += k
    return np.quantile(np.concatenate(m), [0.025, 0.975])


def spearman_rows(scores, err, rng):
    """Spearman correlation of each score with the error, and the paired difference to the first score."""
    n, r = len(err), {k: rankdata(v) for k, v in scores.items()}
    e = rankdata(err)
    draws = {k: [] for k in r}
    for _ in range(CFG["bootstrap_rank"]):
        i = rng.integers(0, n, n)
        for k, a in r.items():
            draws[k].append(np.corrcoef(a[i], e[i])[0, 1])
    first = next(iter(r))
    out = []
    for k, a in r.items():
        rho, d = np.corrcoef(a, e)[0, 1], np.array(draws[first]) - np.array(draws[k])
        lo, hi = np.quantile(draws[k], [0.025, 0.975])
        dlo, dhi = np.quantile(d, [0.025, 0.975]) if k != first else (0.0, 0.0)
        out.append(dict(score=k, genes=n, spearman=rho, ci_lo=lo, ci_hi=hi, learned_minus=np.corrcoef(r[first], e)[0, 1] - rho,
                        diff_lo=dlo, diff_hi=dhi))
    return out


class Line:
    """Universe and usage of one line. Arrays are per transcript group, genes in blocks."""

    def __init__(self, models, tpm, short_reads, long_reads):
        g = pd.factorize(models.gene)[0]
        per = lambda x: np.bincount(g, weights=x)  # noqa: E731
        ok = per(short_reads) >= CFG["min_short_reads"]
        for x in long_reads.values():
            ok &= per(x) >= CFG["min_long_reads"]
        ok &= per(tpm) > 0
        keep = ok[g]
        self.m = models[keep].reset_index(drop=True)
        self.keep = keep
        self.g = pd.factorize(self.m.gene)[0]
        self.start = np.flatnonzero(np.r_[True, np.diff(self.g) > 0])
        self.size = np.diff(np.r_[self.start, len(self.g)])
        self.G = len(self.start)
        self.gene = self.m.gene.values[self.start]
        self.q = share(tpm[keep], self.start, self.size)
        self.nS = np.add.reduceat(short_reads[keep], self.start)
        self.rho = np.add.reduceat(tpm[keep], self.start)
        self.rho = self.rho / self.rho.sum()
        self.reads = {k: v[keep] for k, v in long_reads.items()}
        self.usage = {k: share(v[keep], self.start, self.size) for k, v in long_reads.items()}
        self.K = self.m.K.values[self.start]
        self.bias = self.m.bias.values[self.start]
        self.known = np.isfinite(self.bias)
        m = self.q + CFG["reference_floor"]
        self.prior = share(m, self.start, self.size)
        self.v = 1 - rows_sq(self.prior, self.start)

    def err(self, u, truth):
        return rows_sq(u - self.usage[truth], self.start)

    def corrected(self):
        u = np.maximum(self.q + self.m.delta.values, 0.0)
        s = share(u, self.start, self.size)
        empty = np.repeat(np.add.reduceat(u, self.start) <= 0, self.size)
        return np.where(empty, self.q, s)


def panels(L, b, k, B):
    b = np.where(np.isfinite(b), b, np.nanmean(b))

    def value(lam):
        return bias_value(lam, b, L.v, CFG["kappa_short"])

    pan = {"learned": capacity_panel(value, L.rho, B, k)}
    if k < L.G:
        K = np.where(np.isfinite(L.K), L.K, -np.inf)
        pan.update(K=_topk(K, k), K_expr50=_topk(K, k, L.rho >= np.quantile(L.rho, 0.5)), expr=_topk(L.rho, k),
                   lowdepth=_topk(-L.nS, k))
    return pan


def panel_error(L, S, B, truths):
    """Mean error per gene and truth when B reads of the ONT cDNA library go to the genes of S."""
    kappa, R = CFG["kappa_short"], CFG["replicates"]
    counts = np.rint(L.reads["ont"]).astype(np.int64)
    total = np.add.reduceat(counts, L.start)
    p = total[S] / total[S].sum()
    ns = np.random.default_rng([CFG["seed"], 7]).multinomial(B, p, size=R)
    base = {t: L.err(L.prior, t) for t in truths}
    out = {t: base[t].copy() for t in truths}
    for j, i in enumerate(S):
        if not ns[:, j].any():
            continue
        a = slice(L.start[i], L.start[i] + L.size[i])
        z, q = counts[a], L.prior[a]
        th = np.empty((R, len(q)))
        for r in range(R):
            n = min(int(ns[r, j]), int(total[i]))
            x = np.random.default_rng([CFG["seed"], r, int(i), n]).multivariate_hypergeometric(z, n) if n else 0.0
            th[r] = (kappa * q + x) / (kappa + n)
        for t in truths:
            out[t][i] = ((th - L.usage[t][a]) ** 2).sum(1).mean()
    return base, out


def analyse(L, line, others=None):
    """All tables of one line. `others`: per-gene bias learned from the other seven lines (descriptive arm)."""
    rng = np.random.default_rng([CFG["seed"], 17])
    seeds = lambda: np.random.default_rng([CFG["seed"], 9])  # noqa: E731
    T = {k: [] for k in ("scores", "panels", "correction", "depth", "long_types")}

    # X1: which score predicts the error of the short-read estimate
    ok = L.known & np.isfinite(L.K)
    for t in LONG:
        e = L.err(L.q, t)
        for r in spearman_rows({"learned_bias": L.bias[ok], "K": L.K[ok], "short_reads": -L.nS[ok]}, e[ok], rng):
            T["scores"].append(dict(line=line, truth=NAMES[t], short_read_error=e[ok].mean(), **r))
        fifth = np.argsort(np.argsort(L.nS, kind="stable"), kind="stable") * 5 // L.G
        for f in range(5):
            s = fifth == f
            T["depth"].append(dict(line=line, truth=NAMES[t], fifth=f + 1, genes=int(s.sum()),
                                   median_short_reads=np.median(L.nS[s]), short_read_error=e[s].mean(),
                                   median_error=np.median(e[s]), sampling_error=(L.v[s] / L.nS[s]).mean()))
    for a, c in (("ont", "dRNA"), ("ont", "pb"), ("dRNA", "pb")):
        e = L.err(L.usage[a], c)
        T["long_types"].append(dict(line=line, a=NAMES[a], b=NAMES[c], genes=L.G, difference=e.mean(), median=np.median(e)))

    # X2, X3: panels
    truths = ["dRNA", "pb"]
    for k in (CFG["panel_size"], L.G):
        for B in CFG["budgets"]:
            pan = panels(L, L.bias, k, B)
            if k == L.G:
                pan = {"learned_free": pan["learned"], "none": np.arange(L.G)}
            if others is not None:
                pan["same_study_free" if k == L.G else "same_study"] = panels(L, others, k, B)["learned"]
            res = {}
            for name, S in pan.items():
                base, res[name] = panel_error(L, S, B, truths)
            for name, e in res.items():
                T["panels"].append(dict(k=k, B=B, name=name, genes=len(pan[name]),
                                        with_learned_bias=int(L.known[pan[name]].sum()), base=base, err=e))
    rows = []
    for B in CFG["budgets"]:
        arms = {r["name"]: r for r in T["panels"] if r["B"] == B}
        for t in truths:
            for name, r in arms.items():
                b0, e = r["base"][t], r["err"][t]
                row = dict(line=line, truth=NAMES[t], budget=B, panel=name, panel_genes=r["genes"],
                           with_learned_bias=r["with_learned_bias"], universe=L.G, short_read_error=b0.mean(), error=e.mean(),
                           removed=(b0 - e).mean(), removed_share=(b0 - e).sum() / b0.sum())
                for ref in ("learned", "learned_free"):
                    d = e - arms[ref]["err"][t]
                    lo, hi = boot_mean(d, seeds()) if name != ref else (0.0, 0.0)
                    row.update({f"excess_over_{ref}": d.mean(), f"lo_{ref}": lo, f"hi_{ref}": hi})
                rows.append(row)
    T["panels"] = rows

    # X4, X5: no new long reads
    fixed, copied = L.corrected(), share(L.m.long.values, L.start, L.size)
    has = L.known & (np.add.reduceat(L.m.long.values, L.start) > 0)
    shared = L.m.shared.values
    for t in LONG:
        for scope in ("all_transcripts", "shared_transcripts"):
            if scope == "all_transcripts":
                sel = has
                e = {n: L.err(u, t) for n, u in (("short", L.q), ("corrected", fixed), ("copied", copied))}
            else:
                part = lambda u: share(np.where(shared, u, 0.0), L.start, L.size)  # noqa: E731
                sel = has & np.all([np.add.reduceat(np.where(shared, u, 0.0), L.start) > 0
                                    for u in (L.q, fixed, L.usage[t])], axis=0)
                e = {n: rows_sq(part(u) - part(L.usage[t]), L.start)
                     for n, u in (("short", L.q), ("corrected", fixed), ("copied", copied))}
            row = dict(line=line, truth=NAMES[t], scope=scope, genes=int(sel.sum()), **{n: x[sel].mean() for n, x in e.items()})
            for a, c in (("short", "corrected"), ("short", "copied"), ("copied", "corrected")):
                d = e[a][sel] - e[c][sel]
                lo, hi = boot_mean(d, seeds())
                row.update({f"{a}_minus_{c}": d.mean(), f"lo_{a}_{c}": lo, f"hi_{a}_{c}": hi})
            row["share_improved"] = float((e["corrected"][sel] < e["short"][sel]).mean())
            T["correction"].append(row)
    return {k: pd.DataFrame(v) for k, v in T.items()}


def load_line(line, models, group):
    n, x, info, sirv = len(models), {}, [], []
    for t in ["ill"] + LONG:
        x[t], i, s = load_counts(os.path.join(WORK, "raw", f"longbench_{t}_bulk_{line}.tsv.gz"), group, n)
        info.append(dict(line=line, data=t, **i))
        sirv.append(s.assign(line=line, data=t))
        assert i["matched_rows"] > 0.5 * n, (line, t, i)
    return x, info, pd.concat(sirv)


def sirv_table(s):
    """Error against the known equal amounts of SIRV Set 4 (mix E0), per gene and data type."""
    rows = []
    for (line, data, gene), v in s.groupby(["line", "data", "gene"]):
        if v.reads.sum() > 0:
            u = v.amount / v.amount.sum()
            rows.append(dict(line=line, data=data, gene=gene, isoforms=len(v), reads=v.reads.sum(),
                             error=((u - 1 / len(v)) ** 2).sum()))
    return pd.DataFrame(rows)


def run_line(line):
    models, group = pickle.load(open(os.path.join(WORK, "models.pkl"), "rb"))
    x, info, sirv = load_line(line, models, group)
    L = Line(models, x["ill"]["tpm"], x["ill"]["reads"], {t: x[t]["reads"] for t in LONG})
    if L.G < CFG["min_genes"]:
        print(line, "not tested:", L.G, "genes")
        return
    # bias in the other seven lines of the same study, for the descriptive arm
    total, seen = np.zeros(len(models)), np.zeros(len(models))
    for o in CFG["lines"]:
        if o != line:
            y, _, _ = load_line(o, models, group)
            M = Line(models, y["ill"]["tpm"], y["ill"]["reads"], {t: y[t]["reads"] for t in LONG})
            idx = np.flatnonzero(M.keep)
            total[idx] += np.repeat(M.err(M.q, "ont"), M.size)
            seen[idx] += 1
    others = np.divide(total, seen, out=np.full(len(models), np.nan), where=seen > 0)[L.keep][L.start]
    out = analyse(L, line, others)
    out["files"], out["sirv"] = pd.DataFrame(info), sirv_table(sirv)
    out["universe"] = pd.DataFrame([dict(line=line, genes=L.G, with_learned_bias=int(L.known.sum()), with_K=int(np.isfinite(L.K).sum()),
                                         median_isoforms=np.median(L.size), median_short_reads=np.median(L.nS),
                                         **{f"median_{NAMES[t]}_reads": np.median(np.add.reduceat(L.reads[t], L.start)) for t in LONG},
                                         shared_transcript_share=float(L.usage["ont"][L.m.shared.values].sum() / L.known.sum()))])
    pickle.dump(out, open(os.path.join(WORK, f"longbench_{line}.pkl"), "wb"))
    print(line, L.G, "genes done", flush=True)


# ---------------------------------------------------------------------------------------------------------------
# criteria

def criteria(t):
    """One row per criterion and cell."""
    rows = []

    def add(c, line, truth, value, lo, hi, note=""):
        rows.append(dict(criterion=c, line=line, truth=truth, value=value, ci_lo=lo, ci_hi=hi, passed=bool(lo > 0), note=note))

    for r in t["scores"].query("score == 'K'").itertuples():
        add("X1", r.line, r.truth, r.learned_minus, r.diff_lo, r.diff_hi)
    main = t["panels"].query(f"budget == {CFG['budget']}")
    for (line, truth), v in main.groupby(["line", "truth"], sort=False):
        v = v.set_index("panel")
        add("X2a", line, truth, v.at["K", "excess_over_learned"], v.at["K", "lo_learned"], v.at["K", "hi_learned"])
        best = v.loc[RULES].error.idxmin()
        add("X2b", line, truth, v.at[best, "excess_over_learned"], v.at[best, "lo_learned"], v.at[best, "hi_learned"], best)
        add("X3", line, truth, v.at["none", "excess_over_learned_free"], v.at["none", "lo_learned_free"],
            v.at["none", "hi_learned_free"])
    for r in t["correction"].query("scope == 'all_transcripts'").itertuples():
        add("X4", r.line, r.truth, r.short_minus_corrected, r.lo_short_corrected, r.hi_short_corrected)
    return pd.DataFrame(rows).sort_values("criterion", kind="stable")


def collect():
    parts = [pickle.load(open(p, "rb")) for p in (os.path.join(WORK, f"longbench_{ln}.pkl") for ln in CFG["lines"]) if os.path.exists(p)]
    t = {k: pd.concat([p[k] for p in parts], ignore_index=True) for k in parts[0]}
    t["criteria"] = criteria(t)
    for k, v in t.items():
        v.to_csv(os.path.join(OUT, f"longbench_{k}.tsv"), sep="\t", index=False, float_format="%.6g")
    print(t["criteria"].groupby("criterion").passed.agg(["sum", "size"]))


def main():
    ap = argparse.ArgumentParser()
    for a in ("reference", "models", "download", "all", "collect"):
        ap.add_argument(f"--{a}", action="store_true")
    ap.add_argument("--line")
    ap.add_argument("--gtf", default=os.path.join(WORK, "ref", "gencode.v44.annotation.gtf.gz"))
    a = ap.parse_args()
    if a.reference:
        make_reference()
    if a.models:
        m = make_models(a.gtf)
        pickle.dump(m, open(os.path.join(WORK, "models.pkl"), "wb"))
        print("models", m[0].gene.nunique(), "genes", len(m[0]), "transcript groups")
    if a.download:
        download()
    if a.line:
        run_line(a.line)
    if a.all:
        for i in range(0, len(CFG["lines"]), 4):
            ps = [subprocess.Popen([sys.executable, "-m", "heldout.longbench", "--line", ln], cwd=ROOT)
                  for ln in CFG["lines"][i:i + 4]]
            assert all(p.wait() == 0 for p in ps)
    if a.collect:
        collect()


if __name__ == "__main__":
    main()
