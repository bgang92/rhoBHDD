"""Compare keyed scientific records, independently reconstruct MWAS tables, and test original seeds."""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from design import OUTPUT, ROOT, cells
from run_camt import batch as camt_batch
from run_simulations import replicate
from summarize import write_performance, write_diagnostics

REFERENCE = ROOT.parents[1] / "reference/main"
PERFORMANCE_KEYS = ["cell", "rep", "method"]
FILES = {
    "simulation_replicates.csv.gz": PERFORMANCE_KEYS, "simulation_pi_replicates.csv": ["cell", "rep"],
    "simulation_summary.csv": ["cell", "method"], "simulation_pi_summary.csv": ["cell"],
    "mwas_joint_replicates.csv": ["rep", "alpha", "method"], "mwas_joint_summary.csv": ["alpha", "method"],
    "mwas_sign_counts.csv": ["draw"], "mwas_sign_rejections.csv": ["draw", "hypothesis"],
    "mwas_sign_summary.csv": ["runs"], "real_splits.csv": ["dataset", "split"],
    "real_split_summary.csv": ["dataset"],
}


def read(folder, name):
    return pd.read_csv(folder / name, float_precision="round_trip")


def same(actual, expected, keys):
    a = actual.set_index(keys, verify_integrity=True).sort_index().sort_index(axis=1)
    b = expected.set_index(keys, verify_integrity=True).sort_index().sort_index(axis=1)
    pd.testing.assert_frame_equal(a, b, check_dtype=False, atol=1e-11, rtol=1e-11)


def verify_outputs(folder, names):
    for name in names:
        same(read(folder, name), read(REFERENCE, name), FILES[name])


def mwas_tables(source, dest):
    members = read(source, "mwas_sign_rejections.csv")
    if members.duplicated().any() or not members.draw.between(1, 100).all() or not members.hypothesis.between(1, 2492).all():
        raise ValueError("Invalid MWAS membership records")
    sets = np.zeros((100, 2492), dtype=np.int32)
    sets[members.draw - 1, members.hypothesis - 1] = 1
    n = sets.sum(axis=1)
    both = sets @ sets.T
    union = n[:, None] + n[None, :] - both
    jac = np.divide(both, union, out=np.ones(both.shape), where=union > 0)
    draws = np.arange(1, 101)
    counts = pd.DataFrame(dict(draw=draws, sign_seed=64001000 + draws, rejections=n))
    same(counts, read(source, "mwas_sign_counts.csv"), ["draw"])
    pd.DataFrame([dict(runs=100, mean_rejections=n.mean(), sd_rejections=n.std(ddof=1),
                       mean_pairwise_jaccard=jac[np.triu_indices(100, 1)].mean())]).to_csv(
        dest / "mwas_sign_summary.csv", index=False)
    split = read(source, "real_splits.csv")
    np.testing.assert_array_equal(np.sort(split.split), range(1, 21))
    np.testing.assert_allclose(split.mhat / 2492, split.pi_hat, atol=1e-12)
    if not (split.dataset.eq("MWAS") & split.hypotheses.eq(2492)).all():
        raise ValueError("Wrong cohort or number of OTUs")
    split.groupby("dataset", as_index=False).agg(splits=("split", "size"), mean_mhat=("mhat", "mean"),
        sd_mhat=("mhat", "std"), mean_pi=("pi_hat", "mean"), sd_pi=("pi_hat", "std"),
        min_pi=("pi_hat", "min"), max_pi=("pi_hat", "max")).to_csv(dest / "real_split_summary.csv", index=False)


def from_records():
    dest = OUTPUT / "results"
    dest.mkdir(parents=True, exist_ok=True)
    pi = read(REFERENCE, "simulation_pi_replicates.csv")
    counts = read(REFERENCE, "simulation_replicates.csv.gz")
    designs = write_performance(counts, dest, pi)
    write_diagnostics(pi.copy(), designs, dest)
    mwas_tables(REFERENCE, dest)
    for name in ("mwas_joint_replicates.csv", "mwas_sign_counts.csv", "mwas_sign_rejections.csv", "real_splits.csv"):
        read(REFERENCE, name).to_csv(dest / name, index=False)
    verify_outputs(dest, [k for k in FILES if k != "mwas_joint_summary.csv"])


def smoke():
    columns = ["cell", "rep", "method", "signals", "rejected", "false", "pi_hat",
               "pi_true_mean", "fraction_at_lower", "fraction_at_upper"]
    counts = read(REFERENCE, "simulation_replicates.csv.gz")
    fitted = read(REFERENCE, "simulation_pi_replicates.csv")
    with TemporaryDirectory() as tmp:
        for cell in (cells()[0], cells()[20]):
            rows = pd.DataFrame(replicate(cell, 1), columns=columns)
            camt_batch((cell, 1, 1, Path(tmp)))
            camt = pd.read_csv(Path(tmp) / f"camt_ref_{cell.id:02}_001_001.csv")
            keys = [*PERFORMANCE_KEYS, "signals", "rejected", "false"]
            expected = counts.loc[(counts.cell == cell.id) & (counts.rep == 1), keys]
            same(pd.concat([rows[keys], camt[keys]]), expected, PERFORMANCE_KEYS)
            np.testing.assert_allclose(rows.pi_hat, fitted.loc[(fitted.cell == cell.id) & (fitted.rep == 1),
                                                               "pi_hat"].item(), atol=1e-11)
            print(f"Original seed, cell {cell.id}, repetition 1: all eleven methods agree.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["records", "smoke", "check-simulations", "check-mwas", "check-all"])
    mode = parser.parse_args().mode
    if mode == "records":
        from_records()
    elif mode == "smoke":
        smoke()
    else:
        names = [n for n in FILES if mode == "check-all" or (n.startswith("simulation") == (mode == "check-simulations"))]
        verify_outputs(OUTPUT / "results", names)
        print(f"Verified {len(names)} files against the reference records.")
