"""Per-gene metrics for the genome-wide rankings.

compute_gene(...) returns one dict (one output row) per gene. Choices that the theory leaves open are fixed here and
written to the output so that every number is traceable:
  W = I (squared error of molecule usage), prior precision lam0 * I on the tangent coordinates,
  flat usage theta = 1/T for the structure-only value, one reference short-read depth n_S for all genes,
  long reads: 3'-anchored, full-length share ff, other reads start uniform with at least MIN_LEN bases.
"""
import numpy as np

from .info import (capture_index, first_read_value, fisher_form_risk, fisher_long, fisher_short_theta, kvalue,
                   tangent_basis)
from .matrices import long_read_components, short_region_matrix

LS = (100, 150, 250)
BASE_L, BASE_FF, BASE_NS, LAM0, MIN_LEN = 150, 0.3, 1000, 1.0, 100
FFS = (0.05, 0.3, 0.7)
NSS = (100, 1000, 10000)
THETA_EPS = 1e-3
NBAR = (10, 100, 1000)  # reads that a gene of median expression receives under the capture panel


def _lens(isos):
    return [sum(e - s for s, e in iso) for iso in isos]


def _sd_ratio(J, U, th):
    """Regime indicator of the numerical checks: max over isoforms of sd_t / theta_t from the Fisher form (U J^-1 U^T)."""
    cov = U @ np.linalg.inv(J) @ U.T
    return float(np.max(np.sqrt(np.maximum(np.diag(cov), 0)) / th))


def _rank_tol(M, rel=1e-9):
    w = np.linalg.eigvalsh(M)
    return int((w > rel * max(w[-1], 1e-300)).sum())


def structure_config_names():
    cfg = [(BASE_L, BASE_FF, BASE_NS)]
    cfg += [(L, BASE_FF, BASE_NS) for L in LS if L != BASE_L]
    cfg += [(BASE_L, ff, BASE_NS) for ff in FFS if ff != BASE_FF]
    cfg += [(BASE_L, BASE_FF, n) for n in NSS if n != BASE_NS]
    return cfg


def cfg_tag(L, ff, nS):
    return f"L{L}_f{int(round(ff * 100)):02d}_n{nS}"


def _combine(Bf, Bt, ff, short_cols):
    Bt = Bt.copy()
    # isoforms with no truncated start positions: all long-read mass is full length
    for t in short_cols:
        if Bt[:, t].sum() == 0:
            Bt[:, t] = Bf[:, t]
    return ff * Bf + (1 - ff) * Bt


def compute_gene(gid, tids, isos, expr=None, theta_floor=THETA_EPS):
    """tids, isos: transcript ids and exon lists of one gene. expr: dict tid -> short-read count, or None."""
    row = {"gene_id": gid, "T_total": len(isos)}
    lens = _lens(isos)
    # identical exon chains: count only
    row["n_identical_isoforms"] = len(isos) - len({tuple(i) for i in isos})
    # ---- K for each read length ----
    for L in LS:
        keep = [i for i, n in enumerate(lens) if n >= L]
        row[f"T_used_L{L}"] = len(keep)
        if len(keep) == 0:
            row.update({f"K_L{L}": np.nan, f"rank_L{L}": 0, f"S_L{L}": 0})
        elif len(keep) == 1:
            row.update({f"K_L{L}": 1.0, f"rank_L{L}": 1, f"S_L{L}": 1})
        else:
            A, eff, _ = short_region_matrix([isos[i] for i in keep], L)
            K, rk = kvalue(A)
            row.update({f"K_L{L}": K, f"rank_L{L}": rk, f"S_L{L}": A.shape[0]})
    # ---- structure-only value of information, flat usage ----
    cfgs = structure_config_names()
    cache = {}
    for L, ff, nS in cfgs:
        keep = [i for i, n in enumerate(lens) if n >= L]
        T = len(keep)
        tag = cfg_tag(L, ff, nS)
        if T < 2:
            row.update({f"voi1_{tag}": np.nan, f"voiD_{tag}": np.nan, f"R0_{tag}": np.nan})
            continue
        if L not in cache:
            sub = [isos[i] for i in keep]
            A, eff, _ = short_region_matrix(sub, L)
            Bf, Bt, _ = long_read_components(sub, MIN_LEN)
            U = tangent_basis(T)
            th = np.full(T, 1.0 / T)
            IS = fisher_short_theta(A, th, eff, U)
            cache[L] = (Bf, Bt, U, th, IS, T)
        Bf, Bt, U, th, IS, T = cache[L]
        B = _combine(Bf, Bt, ff, range(T))
        IL, p, GL = fisher_long(B, th, U)
        J = LAM0 * np.eye(T - 1) + nS * IS
        d1, dD = first_read_value(J, B, th, U, GL, p)
        row[f"voi1_{tag}"] = d1
        row[f"voiD_{tag}"] = dD
        row[f"R0_{tag}"] = fisher_form_risk(J)
        row[f"sdr_{tag}"] = _sd_ratio(J, U, th)
        if (L, ff, nS) == (BASE_L, BASE_FF, BASE_NS):
            # identifiability diagnostics at the base configuration (no prior)
            row["rankS_theta"] = _rank_tol(IS)
            row["rankJ_joint"] = _rank_tol(nS * IS + 100 * IL)
            row["rankL_f05"] = _rank_tol(fisher_long(_combine(Bf, Bt, 0.05, range(T)), th, U)[0])
            row["rankL_f100"] = _rank_tol(fisher_long(Bf, th, U)[0])
            row["dimTangent"] = T - 1
    # ---- expression-aware quantities ----
    if expr is not None:
        L = BASE_L
        keep = [i for i, n in enumerate(lens) if n >= L]
        T = len(keep)
        cnt = np.array([expr.get(tids[i], 0.0) for i in keep])
        row["n_S_expr"] = float(sum(expr.get(t, 0.0) for t in tids))  # all transcripts of the gene
        row["n_S_expr_used"] = float(cnt.sum())
        if T >= 2 and cnt.sum() > 0:
            sub = [isos[i] for i in keep]
            A, eff, _ = short_region_matrix(sub, L)
            Bf, Bt, _ = long_read_components(sub, MIN_LEN)
            B = _combine(Bf, Bt, BASE_FF, range(T))
            U = tangent_basis(T)
            mol = cnt / eff                       # molecule abundance ~ counts / effective length
            row["mol_abund_expr"] = float(mol.sum())
            th = mol / mol.sum()
            th = (th + theta_floor) / (1 + T * theta_floor)
            IS = fisher_short_theta(A, th, eff, U)
            IL, p, GL = fisher_long(B, th, U)
            nS = row["n_S_expr_used"]
            J = LAM0 * np.eye(T - 1) + nS * IS
            row["voi1_expr"], row["voiD_expr"] = first_read_value(J, B, th, U, GL, p)
            row["R0_expr"] = fisher_form_risk(J)
            row["sdr_expr"] = _sd_ratio(J, U, th)
            row["_J0"] = J
            row["_IL"] = IL
    return row
