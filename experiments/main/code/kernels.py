"""Gaussian conditional mixtures and normal-reference bandwidths used in Sections 3–4."""
import numpy as np
from scipy.sparse import csr_matrix
from numba import njit

LOG2PI = np.log(2 * np.pi)
EPS = 1e-16


def hns(s):
    s = np.asarray(s).reshape(len(s), -1)
    n, d = s.shape
    return (4 / (n * (d + 2))) ** (2 / (d + 4)) * np.atleast_2d(np.cov(s.T, ddof=1))


def bw_nrd0(x):
    sd = x.std(ddof=1)
    iqr = np.diff(np.quantile(x, [0.25, 0.75]))[0]
    scale = min(sd, iqr / 1.34) or sd or abs(x[0]) or 1.0
    return 0.9 * scale * len(x) ** (-0.2)


def cardinal(values, start, step, length):
    """Six neighboring nodes interpolate a smooth one-dimensional Gaussian kernel."""
    pos = (values - start) / step
    base = np.clip(np.floor(pos).astype(int) - 2, 0, length - 6)
    offsets = np.arange(6)
    ids = base[:, None] + offsets
    u = (pos - base)[:, None]
    coeff = np.ones((len(values), 6))
    for j in offsets:
        other = offsets[offsets != j]
        coeff[:, j] = np.prod((u - other) / (j - other), axis=1)
    return csr_matrix(
        (coeff.ravel(), (np.repeat(np.arange(len(values)), 6), ids.ravel())),
        shape=(len(values), length),
    )


class Smooth1D:
    """Gaussian sums on a covariate grid, with sixth-order interpolation on each end."""

    def __init__(self, s, train, resolution=6):
        self.s = np.asarray(s).ravel()
        self.train = train
        self.h = np.sqrt(hns(self.s[train])[0, 0])
        step = self.h / resolution
        start = self.s.min() - 3 * step
        length = int(np.ceil((self.s.max() - start) / step)) + 4
        nodes = start + step * np.arange(length)
        self.map = cardinal(self.s, start, step, length)
        self.deposit = self.map[train].T.tocsr()
        # A sparse band is adequate up to machine precision for regular cells.
        delta = (nodes[:, None] - nodes[None, :]) / self.h
        kernel = np.exp(-0.5 * delta**2)
        kernel[np.abs(delta) > 14] = 0.0
        self.kernel = csr_matrix(kernel)

    def project(self, values, ids):
        return self.map[ids] @ (self.kernel @ (self.deposit @ values))

    def coords(self, ids):
        return self.s[ids, None] / self.h


class Pooled:
    def __init__(self, n, train):
        self.train = train
        self.n = n

    def project(self, values, ids):
        return np.broadcast_to(values.sum(axis=0), (len(ids), values.shape[1]))

    def coords(self, ids):
        return np.zeros((len(ids), 1))


def smoother(s, train, resolution=6, bandwidth_multiplier=1.0):
    """One-dimensional covariate smoother used by each function in Sections 3 and 4."""
    if s is None or np.asarray(s).ndim > 1 and np.asarray(s).shape[1] != 1:
        raise ValueError("Supply one covariate per fit, or use the pooled fit.")
    if bandwidth_multiplier != 1.0:
        raise ValueError("This numerical study uses the normal-reference bandwidth.")
    return Smooth1D(s, train, resolution)


def bh_tau(p):
    ordered = np.sort(p)
    accept = np.flatnonzero(ordered <= 0.9 * np.arange(1, len(p) + 1) / len(p))
    return ordered[accept[-1]] if len(accept) else 1.0


def estimate_pi(sm, p_train, ids):
    tau = bh_tau(p_train)
    if tau >= 1:
        return np.full(len(ids), EPS)
    values = np.column_stack((np.ones(len(p_train)), p_train >= tau))
    sums = sm.project(values, ids)
    bad = sums[:, 0] < 1e-5
    for i in np.flatnonzero(bad):
        delta = sm.coords(sm.train) - sm.coords(ids[i : i + 1])
        logk = -0.5 * np.sum(delta * delta, axis=1)
        weights = np.exp(logk - logk.max())
        sums[i] = weights @ values
    return np.clip(1 - sums[:, 1] / ((1 - tau) * sums[:, 0]), EPS, 1 - EPS)


@njit(cache=True)
def exact_log_density(x, targets, xtrain, traincoords, logw, bandwidth):
    """Direct log-sum-exp evaluation, including remote observations and tiny densities."""
    out = np.empty(len(x))
    for i in range(len(x)):
        dn = -np.inf
        nm = -np.inf
        summed_d = 0.0
        summed_n = 0.0
        for j in range(len(xtrain)):
            if not np.isfinite(logw[j]):
                continue
            dist = 0.0
            for k in range(traincoords.shape[1]):
                dist += (targets[i, k] - traincoords[j, k]) ** 2
            d = logw[j] - 0.5 * dist
            t = d - 0.5 * ((x[i] - xtrain[j]) / bandwidth) ** 2
            if d > dn:
                summed_d = summed_d * np.exp(dn - d) + 1.0
                dn = d
            else:
                summed_d += np.exp(d - dn)
            if t > nm:
                summed_n = summed_n * np.exp(nm - t) + 1.0
                nm = t
            else:
                summed_n += np.exp(t - nm)
        out[i] = nm + np.log(summed_n) - dn - np.log(summed_d) - np.log(bandwidth) - 0.5 * LOG2PI
    return out


def exact_at(sm, ids, x, xtrain, weights, bw):
    with np.errstate(divide="ignore"):
        logw = np.log(weights)
    return exact_log_density(
        np.ascontiguousarray(x),
        np.ascontiguousarray(sm.coords(ids)),
        xtrain,
        np.ascontiguousarray(sm.coords(sm.train)),
        logw,
        bw,
    )


def density_grid(sm, ids, xtrain, weights, bw, grid, basis):
    # x-direction values are the actual Gaussian kernels at the tabulation nodes.
    mass = sm.project(weights[:, None], ids)[:, 0]
    mass = np.maximum(mass, np.finfo(float).tiny)
    pooled = isinstance(sm, Pooled)
    pick = ids[:1] if pooled else ids
    sums = sm.project(weights[:, None] * basis, pick)
    den = sums / mass[: len(pick), None]
    logden = np.log(np.maximum(den, np.finfo(float).tiny))
    return logden, (den < 1e-11), pooled


def observed_logpdf(sm, ids, x, xtrain, weights, bw, grid, tab, poor, pooled):
    row = np.zeros(len(ids), dtype=int) if pooled else np.arange(len(ids))
    pos = (x - grid[0]) / (grid[1] - grid[0])
    left = np.clip(np.floor(pos).astype(int), 0, len(grid) - 2)
    frac = pos - left
    y = tab[row, left] + frac * (tab[row, left + 1] - tab[row, left])
    bad = (pos < 0) | (pos > len(grid) - 1) | poor[row, left] | poor[row, left + 1]
    if np.any(bad):
        y[bad] = exact_at(sm, ids[bad], x[bad], xtrain, weights, bw)
    return y


def repair_null(sm, ids, xt, weights, bw, grid, tab, poor, pooled, draws):
    # Evaluate small densities directly only at nodes that a generated null value uses.
    width = grid[1] - grid[0]
    if pooled:
        nodes = np.flatnonzero(poor[0])
        if len(nodes):
            tab[0, nodes] = exact_at(
                sm, np.repeat(ids[0], len(nodes)), grid[nodes], xt, weights, bw
            )
        return
    for first in range(0, len(ids), 256):
        candidates = poor[first : first + 256]
        if not np.any(candidates):
            continue
        left = np.floor((draws[first : first + 256] - grid[0]) / width).astype(int)
        used = np.zeros(candidates.shape, dtype=bool)
        row_ids = np.arange(len(candidates))[:, None]
        used[row_ids, left] = True
        used[row_ids, left + 1] = True
        rows, cols = np.where(candidates & used)
        if len(rows):
            rows += first
            tab[rows, cols] = exact_at(sm, ids[rows], grid[cols], xt, weights, bw)
