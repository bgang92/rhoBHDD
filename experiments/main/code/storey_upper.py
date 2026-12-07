"""Replay both adaptive BH benchmarks on the original R2 data and fitted proportions."""
import numpy as np
import pandas as pd
from scipy.special import ndtr

from design import ALPHA, BASE_SEED, REPS, OUTPUT, cells, generate
from methods import bh, storey_bh

TAILS = (("BH", "Storey-BH"), ("BH (one-sided)", "Storey-BH (one-sided)"))


def complete(archive, diagnostics=None):
    """Recompute adaptive BH for both tails using the corresponding fitted prior."""
    reference = archive.set_index(["cell", "rep", "method"], verify_integrity=True)
    if "base_seed" in archive and not archive.base_seed.eq(BASE_SEED).all():
        raise ValueError("The saved outcomes and data generator use different seeds.")
    if diagnostics is None:
        diagnostics = pd.read_csv(OUTPUT / "results/simulation_pi_replicates.csv",
                                  float_precision="round_trip")
    priors = diagnostics.set_index(["cell", "rep"], verify_integrity=True).pi_hat
    expected = pd.MultiIndex.from_product(
        [[cell.id for cell in cells()], range(1, REPS + 1)], names=["cell", "rep"]
    )
    if not priors.index.sort_values().equals(expected):
        raise ValueError("One fitted rho-BH.DD proportion is required per original dataset.")

    rows = []
    for cell in cells():
        for rep in range(1, REPS + 1):
            x, truth, *_ = generate(cell, rep)
            mean_nonnull = priors.at[(cell.id, rep)]
            signals = int(truth.sum())
            for (baseline, method), p in zip(TAILS, (2 * ndtr(-np.abs(x)), ndtr(-x))):
                ordinary = bh(p, ALPHA)
                observed = reference.loc[(cell.id, rep, baseline)]
                if (signals, int(ordinary.sum()), int((ordinary & ~truth).sum())) != (
                    observed.signals, observed.rejected, observed.false
                ):
                    raise ValueError(f"Original {baseline} outcome differs in {cell.id}/{rep}.")
                mask = storey_bh(p, ALPHA, mean_nonnull)
                rows.append(dict(cell=cell.id, rep=rep, method=method, signals=signals,
                                 rejected=int(mask.sum()), false=int((mask & ~truth).sum())))
    old_storey = archive.method.isin([method for _, method in TAILS])
    fixed_methods = archive.loc[~old_storey, ["cell", "rep", "method", "signals", "rejected", "false"]]
    return pd.concat([fixed_methods, pd.DataFrame(rows)], ignore_index=True)
