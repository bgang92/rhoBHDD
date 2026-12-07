"""Compute complete paired simulation outcomes and checkpoint each batch."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import ndtr
from design import ALPHA, B, ROOT, REPS, cells, generate, rng
from methods import bh, laws_path, oracle, step_up, rho_fit, rho_rules, storey_bh


def replicate(cell, rep):
    x, truth, pi, mu, s1, s2, split = generate(cell, rep)
    p = 2 * ndtr(-abs(x))
    upper = ndtr(-x)
    # One matrix of independent null draws, paired across the two DD fits.
    normal = rng(cell.id, rep, 2).standard_normal((len(x), B))
    fit = rho_fit(x, s1, s2, split, lambda ids: normal[ids])
    mean_nonnull = fit[0].mean()
    dd, clfdr, ebh = rho_rules(fit, ALPHA)
    pooled = rho_fit(x, None, None, split, lambda ids: normal[ids], pooled=True)
    no_side = rho_rules(pooled, ALPHA)[0]
    laws, law_fdp = laws_path(p, s1)
    decisions = {
        "BH": bh(p, ALPHA),
        "BH (one-sided)": bh(upper, ALPHA),
        "Storey-BH": storey_bh(p, ALPHA, mean_nonnull),
        "Storey-BH (one-sided)": storey_bh(upper, ALPHA, mean_nonnull),
        "LAWS": step_up(laws, law_fdp, ALPHA),
        "rho-BH.OR": oracle(x, pi, mu, ALPHA),
        "rho-BH.DD": dd,
        "rho-BH.DD (no side)": no_side,
        "Clfdr": clfdr,
        "e-BH": ebh,
    }
    signals = int(truth.sum())
    return [
        (
            cell.id,
            rep,
            name,
            signals,
            int(dec.sum()),
            int(np.sum(dec & ~truth)),
            mean_nonnull,
            pi.mean(),
            np.mean(fit[0] <= 1e-16),
            np.mean(fit[0] >= 1 - 1e-16),
        )
        for name, dec in decisions.items()
    ]


def batch(job):
    cell, first, last, cache = job
    dest = cache / f"rho_{cell.id:02}_{first:03}_{last:03}.csv"
    if dest.exists():
        return
    rows = []
    for rep in range(first, last + 1):
        rows.extend(replicate(cell, rep))
    df = pd.DataFrame(
        rows,
        columns=[
            "cell",
            "rep",
            "method",
            "signals",
            "rejected",
            "false",
            "pi_hat",
            "pi_true_mean",
            "fraction_at_lower",
            "fraction_at_upper",
        ],
    )
    partial = dest.with_suffix(".part")
    df.to_csv(partial, index=False)
    partial.replace(dest)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--cache", type=Path, required=True)
    args = parser.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    jobs = [
        (cell, start, start + 4, args.cache) for cell in cells() for start in range(1, REPS + 1, 5)
    ]
    with ProcessPoolExecutor(args.workers) as pool:
        futures = [pool.submit(batch, job) for job in jobs]
        for n, future in enumerate(as_completed(futures), 1):
            future.result()
            if n % 10 == 0:
                print(f"Other simulation methods: {n*5}/3000", flush=True)
    files = [args.cache / f"rho_{c.id:02}_{a:03}_{b:03}.csv" for c, a, b, _ in jobs]
    pd.concat([pd.read_csv(f) for f in files]).to_csv(
        args.cache / "rho_replicates.csv", index=False
    )
