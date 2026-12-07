"""Collect paired counts. Mean FDP, ratio-of-totals mFDR and power are distinct quantities."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from design import OUTPUT, BASE_SEED, REPS, cells
from storey_upper import complete


def assemble(cache):
    res = OUTPUT / "results"
    rho = pd.read_csv(cache / "rho_replicates.csv", float_precision="round_trip")
    camt = pd.read_csv(cache / "camt_replicates.csv")
    diagnostics = rho.loc[
        rho.method == "rho-BH.DD",
        ["cell", "rep", "pi_hat", "pi_true_mean", "fraction_at_lower", "fraction_at_upper"],
    ].copy()
    keep = ["cell", "rep", "method", "signals", "rejected", "false"]
    designs = write_performance(pd.concat([rho[keep], camt[keep]], ignore_index=True), res, diagnostics)
    write_diagnostics(diagnostics, designs, res)


def write_performance(counts, res, diagnostics=None):
    counts = complete(counts, diagnostics)
    assert len(counts) == 30 * REPS * 11
    assert counts.groupby(["cell", "rep"]).method.nunique().eq(11).all()
    assert counts.groupby(["cell", "rep"]).signals.nunique().eq(1).all()
    assert not counts.duplicated(["cell", "rep", "method"]).any()
    counts["true"] = counts.rejected - counts.false
    assert (
        (0 <= counts["true"])
        & (counts["true"] <= counts.signals)
        & (0 <= counts.false)
        & (counts.false <= 5000 - counts.signals)
    ).all()
    counts["fdp"] = counts.false / counts.rejected.clip(lower=1)
    counts["power"] = counts["true"] / counts.signals
    counts["base_seed"] = BASE_SEED
    counts.sort_values(["cell", "rep", "method"], inplace=True)
    counts.to_csv(
        res / "simulation_replicates.csv.gz",
        index=False,
        compression={"method": "gzip", "mtime": 0},
    )
    designs = pd.DataFrame(
        [
            dict(
                cell=c.id,
                experiment=c.experiment,
                panel=c.panel,
                parameter=(
                    "k_t"
                    if c.experiment == "bivariate"
                    else ("mu" if c.panel == "Signal strength" else "pi_block")
                ),
                value=c.value,
                k_c=c.kc or np.nan,
                k_d=c.kd or np.nan,
                k_f=c.kf or np.nan,
            )
            for c in cells()
        ]
    )
    summary = (
        counts.groupby(["cell", "method"])
        .agg(
            n=("rep", "size"),
            fdr=("fdp", "mean"),
            power=("power", "mean"),
            mean_rejections=("rejected", "mean"),
            mean_false=("false", "mean"),
            mcse_fdr=("fdp", "sem"),
            mcse_power=("power", "sem"),
        )
        .reset_index()
    )
    assert summary.n.eq(REPS).all()
    summary["mfdr"] = np.divide(
        summary.mean_false,
        summary.mean_rejections,
        out=np.full(len(summary), np.nan),
        where=summary.mean_rejections.to_numpy() > 0,
    )
    designs.merge(summary, on="cell", validate="one_to_many").to_csv(
        res / "simulation_summary.csv", index=False
    )
    return designs


def write_diagnostics(diagnostics, designs, res):
    diagnostics.sort_values(["cell", "rep"]).to_csv(
        res / "simulation_pi_replicates.csv", index=False
    )
    diagnostics["bias"] = diagnostics.pi_hat - diagnostics.pi_true_mean
    pi_summary = (
        diagnostics.groupby("cell")
        .agg(
            mean_pi_hat=("pi_hat", "mean"),
            sd_pi_hat=("pi_hat", "std"),
            mean_true_pi=("pi_true_mean", "mean"),
            bias=("bias", "mean"),
            min_pi_hat=("pi_hat", "min"),
            max_pi_hat=("pi_hat", "max"),
            mean_local_fraction_lower=("fraction_at_lower", "mean"),
            mean_local_fraction_upper=("fraction_at_upper", "mean"),
        )
        .reset_index()
    )
    designs.merge(pi_summary, on="cell", validate="one_to_one").to_csv(
        res / "simulation_pi_summary.csv", index=False
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--cache", type=Path, required=True)
    assemble(parser.parse_args().cache)
