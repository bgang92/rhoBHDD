"""Testing rules in the manuscript. Quantities on a log scale retain very large signals."""
import numpy as np
from scipy.special import ndtr, expit, logit
from numba import njit
from kernels import (
    EPS,
    LOG2PI,
    Pooled,
    smoother,
    estimate_pi,
    bw_nrd0,
    density_grid,
    observed_logpdf,
    repair_null,
)


def step_up(score, fdp, alpha):
    ordered = np.sort(score)
    ok = np.flatnonzero(fdp <= alpha)
    return score <= ordered[ok[-1]] if len(ok) else np.zeros(len(score), dtype=bool)


def bh(p, alpha, pi0=1.0):
    return step_up(p, np.sort(p) * len(p) * pi0 / np.arange(1, len(p) + 1), alpha)


def storey_bh(p, alpha, mean_nonnull):
    """Adaptive BH with the dataset mean of the cross-fitted rho-BH.DD probabilities."""
    if not 0 <= mean_nonnull < 1:
        raise ValueError("The fitted mean non-null probability must be in [0, 1).")
    return bh(p, alpha, pi0=1 - mean_nonnull)


def laws_path(p, s):
    ids = np.arange(len(p))
    pi = np.clip(estimate_pi(smoother(s, ids), p, ids), 0.0001, 0.9999)
    score = p * (1 - pi) / pi
    return score, np.sort(score) * pi.sum() / np.arange(1, len(p) + 1)


def oracle(x, pi, mu, alpha):
    prior = logit(pi)
    # Under H0 log q_i = mu_i^2/2 - mu_i Z - logit(pi_i), Z ~ N(0,1).
    q = 0.5 * mu * mu - mu * x - prior
    sq = np.sort(q)
    center = 0.5 * mu * mu - prior
    mass = 1 - pi

    def numerator(k):
        return np.dot(mass, ndtr((sq[k - 1] - center) / mu))

    # The numerator is nondecreasing. Search right first, discarding a whole
    # interval only when even its smallest numerator exceeds its largest allowance.
    def search(lo, hi):
        if lo > hi or numerator(lo) > alpha * hi:
            return 0
        if numerator(hi) <= alpha * hi:
            return hi
        mid = (lo + hi) // 2
        return search(mid + 1, hi - 1) or search(lo, mid)

    k = search(1, len(q))
    return q <= sq[k - 1] if k else np.zeros(len(q), dtype=bool)


@njit(cache=True)
def mc_fdp(log_density, grid0, dx, draws, pi, sorted_q):
    n, B = draws.shape
    increments = np.zeros(n + 1)
    # Pre-locate ordinary log-score intervals to avoid repeated full-array searches.
    anchors = np.linspace(-45.0, 45.0, 8193)
    where = np.searchsorted(sorted_q, anchors)
    pooled = log_density.shape[0] == 1
    for i in range(n):
        row = 0 if pooled else i
        shift = np.log1p(-pi[i]) - np.log(pi[i]) - 0.5 * LOG2PI
        weight = (1.0 - pi[i]) / B
        for b in range(B):
            y = draws[i, b]
            position = (y - grid0) / dx
            left = int(position)
            frac = position - left
            g = log_density[row, left] + frac * (
                log_density[row, left + 1] - log_density[row, left]
            )
            q = shift - 0.5 * y * y - g
            lo, hi = 0, n
            if -45.0 <= q < 45.0:
                slot = min(8191, int((q + 45.0) * (8192.0 / 90.0)))
                lo, hi = where[slot], where[slot + 1]
            while lo < hi:
                mid = (lo + hi) // 2
                if sorted_q[mid] < q:
                    lo = mid + 1
                else:
                    hi = mid
            increments[lo] += weight
    return np.cumsum(increments[:-1]) / np.arange(1, n + 1)


def rho_fit(x, s_pi, s_f, split, draw_provider, pooled=False, resolution=6, x_resolution=14,
            bandwidth_multiplier=1.0):
    p = 2 * ndtr(-np.abs(x))
    pi = np.empty(len(x))
    logrho = np.empty(len(x))
    paths = []
    for fold in np.unique(split):
        test = np.flatnonzero(split == fold)
        train = np.flatnonzero(split != fold)
        xtrain = x[train]
        spi = Pooled(len(x), train) if pooled else smoother(s_pi, train, resolution, bandwidth_multiplier)
        sf = spi if pooled or s_pi is s_f else smoother(s_f, train, resolution, bandwidth_multiplier)
        ids = np.r_[train, test]
        props = estimate_pi(spi, p[train], ids)
        pi[test] = props[len(train) :]
        draws = np.ascontiguousarray(draw_provider(test))
        bw = bw_nrd0(xtrain)
        limit = max(6.1, abs(draws.min()) + 0.1, abs(draws.max()) + 0.1)
        dx = min(0.06, bw / x_resolution)
        grid = np.linspace(-limit, limit, int(np.ceil(2 * limit / dx)) + 1)
        basis = np.exp(-0.5 * ((xtrain[:, None] - grid) / bw) ** 2) / (bw * np.sqrt(2 * np.pi))
        unit = np.ones(len(train))
        tab, poor, common = density_grid(sf, train, xtrain, unit, bw, grid, basis)
        logmarg = observed_logpdf(sf, train, xtrain, xtrain, unit, bw, grid, tab, poor, common)
        logpost = np.log1p(-props[: len(train)]) - 0.5 * (LOG2PI + xtrain**2) - logmarg
        weights = -np.expm1(np.minimum(logpost, 0.0))
        if weights.sum() == 0:
            weights = unit
        tab, poor, common = density_grid(sf, test, xtrain, weights, bw, grid, basis)
        logg = observed_logpdf(sf, test, x[test], xtrain, weights, bw, grid, tab, poor, common)
        logrho[test] = -0.5 * (LOG2PI + x[test] ** 2) - logg
        logq = logrho[test] - logit(pi[test])
        repair_null(sf, test, xtrain, weights, bw, grid, tab, poor, common, draws)
        assert np.all(np.isfinite(logq)) and np.all(np.isfinite(tab))
        order = np.sort(logq)
        fdp = mc_fdp(np.ascontiguousarray(tab), grid[0], grid[1] - grid[0], draws, pi[test], order)
        paths.append((test, logq, fdp, np.cumsum(expit(order)) / np.arange(1, len(order) + 1)))
    return pi, logrho, paths


def rho_rules(fit, alpha):
    pi, logrho, paths = fit
    dd = np.zeros(len(pi), bool)
    clfdr = dd.copy()
    for ids, q, fdp, cf in paths:
        dd[ids] = step_up(q, fdp, alpha)
        clfdr[ids] = step_up(q, cf, alpha)
    # e_i=1/rho_i. e-BH orders log(rho_i) increasingly.
    ranks = np.arange(1, len(pi) + 1)
    lhs = np.sort(logrho) + np.log(len(pi) / ranks)
    ebh = step_up(logrho, lhs, np.log(alpha))
    return dd, clfdr, ebh
