"""Joint MAP estimator of molecule usage theta from short-read and long-read class counts (EM, SQUAREM).

Likelihood: short reads y_s ~ multinomial(n_S, A phi), phi = D theta / (l~^T theta); long reads
z_c ~ multinomial(n_L, B theta). With M = A D (rate matrix, columns sum to l~) the short-read class probability is
(M theta)_s / (l~^T theta). The prior is Dirichlet(1 + a). The same estimator is used for every policy.

EM step. Responsibilities r_st = count_s X_st theta_t / (X theta)_s over the stacked rows X = [M ; B] give
R_t = sum_s r_st + a. The M-step maximises sum_t R_t log theta_t - n_S log(l~^T theta) on the simplex:
theta_t = R_t x / (n_S l~_t + nu x), nu = sum R - n_S, and x = l~^T theta is the root of
sum_t R_t x / (n_S l~_t + nu x) = 1 (Newton from the left, monotone because the function is concave).
"""
import numpy as np


def _mstep(R, ell, nS, x0):
    nu = float(R.sum()) - nS
    if nu <= 1e-12 * max(nS, 1.0):
        th = R / ell
        return th / th.sum()
    x = max(x0, 1e-12)
    for _ in range(60):
        den = nS * ell + nu * x
        g = float(np.sum(R * x / den)) - 1.0
        gp = float(np.sum(R * nS * ell / den**2))
        step = g / gp
        xn = x - step
        if xn <= 0:
            xn = x / 2
        if abs(xn - x) <= 1e-13 * x:
            x = xn
            break
        x = xn
    th = R * x / (nS * ell + nu * x)
    return th / th.sum()


def em_map(X, cnt, ell, nS, a, theta0, maxit=3000, tol=1e-10):
    """MAP of theta. X: (rows x T) stacked [A*ell ; B] restricted to rows with cnt > 0. cnt: counts of those rows.
    ell: effective lengths l~ (T). nS: total short reads. a: Dirichlet excess (alpha = 1 + a). Returns (theta, iters)."""
    th = np.maximum(np.asarray(theta0, float), 1e-12)
    th = th / th.sum()

    def F(t):
        u = X @ t
        u = np.maximum(u, 1e-300)
        R = t * (X.T @ (cnt / u)) + a
        return _mstep(R, ell, nS, float(ell @ t))

    it = 0
    while it < maxit:
        t1 = F(th)
        t2 = F(t1)
        r = t1 - th
        v = t2 - t1 - r
        nr, nv = np.linalg.norm(r), np.linalg.norm(v)
        if nr < tol:
            th = t1
            break
        if nv == 0:
            th = t2
            it += 2
            if np.abs(t2 - t1).max() < tol:
                break
            continue
        al = min(-nr / nv, -1.0)
        tn = th - 2 * al * r + al**2 * v
        tn = np.maximum(tn, 1e-14)
        tn = tn / tn.sum()
        tn = F(tn)
        it += 3
        th = tn
        if np.abs(tn - t2).max() < tol and nr < 1e-6:
            break
    return th, it


def stack_rows(A, ell, B, y, z):
    """Build (X, cnt) with only the classes that have a count."""
    ys = np.nonzero(y)[0]
    zs = np.nonzero(z)[0]
    X = np.vstack([A[ys] * ell[None, :], B[zs]]) if len(zs) else A[ys] * ell[None, :]
    cnt = np.concatenate([y[ys], z[zs]]).astype(float)
    return X, cnt


def estimate_gene(A, ell, B, y, z, a, theta0=None, maxit=3000, tol=1e-10):
    """MAP usage from short counts y (per region) and long counts z (per class; may be all zero or None)."""
    T = A.shape[1]
    if z is None:
        z = np.zeros(B.shape[0] if B is not None else 0)
    X, cnt = stack_rows(A, ell, B if B is not None else np.zeros((0, T)), y, z)
    nS = float(y.sum())
    if theta0 is None:
        theta0 = np.full(T, 1.0 / T)
    th, it = em_map(X, cnt, ell, nS, a, theta0, maxit, tol)
    return th, it


def log_posterior(A, ell, B, y, z, a, theta):
    """Log posterior (up to a constant); used in tests."""
    nS = float(y.sum())
    th = np.maximum(theta, 1e-300)
    ps = (A * ell[None, :]) @ th
    out = float(np.sum(y[y > 0] * np.log(np.maximum(ps[y > 0], 1e-300)))) - nS * np.log(ell @ th)
    if z is not None and z.sum() > 0:
        pl = B @ th
        out += float(np.sum(z[z > 0] * np.log(np.maximum(pl[z > 0], 1e-300))))
    return out + a * float(np.sum(np.log(th)))
