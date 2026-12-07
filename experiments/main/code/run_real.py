"""Regenerate Section 4 MWAS randomizations, sensitivity tables, and split-sensitivity tables."""
import argparse
import hashlib
import subprocess
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import ndtri
from design import ROOT, OUTPUT, B
from kernels import estimate_pi, smoother
from methods import rho_fit, rho_rules, laws_path, step_up, bh


def load_inputs():
    data = pd.read_csv(ROOT / "data/mwas.csv.gz", float_precision="round_trip")
    return np.maximum(data.p.to_numpy(), 1e-8), data.zero_count.to_numpy()


def bytestream(path, n, k):
    return np.fromfile(path, dtype=np.uint8).reshape(n, k, order="F")


def paths(dataset, x, side, fit, p):
    result = []
    score, fdp = laws_path(p, side)
    for level in np.arange(1, 21) / 200:
        dd, cl, eb = rho_rules(fit, level)
        decisions = {
            "rho-BH.DD": dd,
            "Clfdr": cl,
            "e-BH": eb,
            "LAWS": step_up(score, fdp, level),
            "BH": bh(p, level),
        }
        for name, mask in decisions.items():
            result.append((dataset, level, name, mask.sum()))
    return pd.DataFrame(result, columns=["dataset", "alpha", "method", "rejections"])


def sign_repetition(task):
    rep, cache = task
    p, side = load_inputs()
    n = len(p)
    signs = bytestream(cache / "mwas_signs.bin", n, 100)[:, rep - 1].astype(float) * 2 - 1
    x = -ndtri(p / 2) * signs
    split = bytestream(cache / "mwas_fixed_split.bin", n, 1).ravel()
    null = np.memmap(cache / "mwas_null.bin", dtype="<f8", mode="r", shape=(n, B), order="F")
    fit = rho_fit(x, side, side, split, lambda ids: null[ids])
    rejection = rho_rules(fit, 0.05)[0]
    return rejection


def joint_repetition(task):
    rep, cache = task
    p, side = load_inputs()
    n = len(p)
    checkpoint = cache / f"rep_{rep:03d}.csv"
    if checkpoint.is_file():
        # Each checkpoint is a complete, atomically written fit for these inputs and seeds.
        saved = pd.read_csv(checkpoint)
        levels = np.arange(1, 21) / 200
        expected = pd.MultiIndex.from_product([levels, ["BH", "Clfdr", "LAWS", "e-BH", "rho-BH.DD"]])
        if (saved.set_index(["alpha", "method"]).index.sort_values().equals(expected)
                and saved.rep.eq(rep).all() and saved.dataset.eq("MWAS").all()
                and pd.api.types.is_integer_dtype(saved.rejections) and saved.rejections.between(0, n).all()):
            return saved
    with tempfile.TemporaryDirectory(dir=cache) as temp:
        work = Path(temp)
        subprocess.run(
            ["Rscript", "--vanilla", str(ROOT / "code/real_seed.R"), temp, str(ROOT / "data"), str(rep)],
            check=True,
        )
        signs = bytestream(work / "sign.bin", n, 1).ravel().astype(float) * 2 - 1
        split = bytestream(work / "split.bin", n, 1).ravel()
        null = np.fromfile(work / "null.bin", dtype="<f8").reshape(n, B, order="F")
        x = -ndtri(p / 2) * signs
        fit = rho_fit(x, side, side, split, lambda ids: null[ids])
        result = paths("MWAS", x, side, fit, p)
        result["rep"] = rep
        staged = work / "counts.csv"
        result.to_csv(staged, index=False)
        staged.replace(checkpoint)
    return result


def joint_runs(cache, workers):
    repetitions = range(1, 101)
    fingerprint = hashlib.sha256()
    for name in ("code/run_real.py", "code/real_seed.R", "code/design.py",
                 "code/kernels.py", "code/methods.py", "data/mwas.csv.gz"):
        fingerprint.update((ROOT / name).read_bytes())
    checkpoints = cache / ("joint-" + fingerprint.hexdigest()[:16])
    checkpoints.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=cache) as temp:
        camt_file = Path(temp) / "camt.csv"
        subprocess.run(
            ["Rscript", "--vanilla", str(ROOT / "code/real_camt.R"), str(ROOT), str(camt_file), "MWAS"],
            check=True,
        )
        # CAMT depends only on the observed p-values and OTU zero counts.
        camt = pd.DataFrame({"rep": repetitions}).merge(pd.read_csv(camt_file), how="cross")
        with ProcessPoolExecutor(workers) as pool:
            fitted = list(pool.map(joint_repetition, [(rep, checkpoints) for rep in repetitions]))
    rows = pd.concat([camt, *fitted], ignore_index=True)
    rows["sign_seed"] = 64001000 + rows.rep
    rows["split_seed"] = 64002000 + rows.rep
    rows["calibration_seed"] = 64003000 + rows.rep
    keys = ["rep", "alpha", "method"]
    if len(rows) != 12000 or rows.duplicated(keys).any():
        raise ValueError("Figure 1 requires 100 runs of six methods at 20 levels.")
    cols = ["rep", "sign_seed", "split_seed", "calibration_seed", "alpha", "method", "rejections"]
    target = OUTPUT / "results/mwas_joint_replicates.csv"
    with tempfile.TemporaryDirectory(dir=target.parent) as temp:
        staged = Path(temp) / target.name
        rows.sort_values(keys)[cols].to_csv(staged, index=False)
        staged.replace(target)


def split_counts(cache):
    rows = []
    p, side = load_inputs()
    n = len(p)
    splits = bytestream(cache / "mwas_splits.bin", n, 20)
    for rep, split in enumerate(splits.T, 1):
        estimates = np.empty(n)
        for fold in (0, 1):
            train = np.flatnonzero(split != fold)
            test = np.flatnonzero(split == fold)
            estimates[test] = estimate_pi(smoother(side, train),
                                          p[train], test)
        rows.append(
            (
                "MWAS",
                rep,
                n,
                estimates.sum(),
                estimates.mean(),
                np.min(estimates),
                np.max(estimates),
                np.sum(estimates <= 1e-16),
                np.sum(estimates >= 1 - 1e-16),
            )
        )
    df = pd.DataFrame(
        rows,
        columns=[
            "dataset",
            "split",
            "hypotheses",
            "mhat",
            "pi_hat",
            "min_local_pi",
            "max_local_pi",
            "local_at_lower",
            "local_at_upper",
        ],
    )
    df.to_csv(OUTPUT / "results/real_splits.csv", index=False)
    stats = (
        df.groupby("dataset", sort=False)
        .agg(
            splits=("split", "size"),
            mean_mhat=("mhat", "mean"),
            sd_mhat=("mhat", "std"),
            mean_pi=("pi_hat", "mean"),
            sd_pi=("pi_hat", "std"),
            min_pi=("pi_hat", "min"),
            max_pi=("pi_hat", "max"),
        )
        .reset_index()
    )
    stats.to_csv(OUTPUT / "results/real_split_summary.csv", index=False)


def sign_runs(cache, workers):
    with ProcessPoolExecutor(workers) as pool:
        sets = np.array(list(pool.map(sign_repetition, [(j, cache) for j in range(1, 101)])))
    counts = sets.sum(axis=1)
    rows, hypotheses = np.nonzero(sets)
    pd.DataFrame({"draw": rows + 1, "hypothesis": hypotheses + 1}).to_csv(
        OUTPUT / "results/mwas_sign_rejections.csv", index=False
    )
    pd.DataFrame(
        {"draw": np.arange(1, 101), "sign_seed": 64001000 + np.arange(1, 101), "rejections": counts}
    ).to_csv(OUTPUT / "results/mwas_sign_counts.csv", index=False)
    membership = sets.astype(int)
    both = membership @ membership.T
    unions = counts[:, None] + counts[None, :] - both
    values = np.divide(both, unions, out=np.ones_like(both, dtype=float), where=unions > 0)
    jaccard = np.mean(values[np.triu_indices(100, k=1)])
    pd.DataFrame(
        [
            dict(
                runs=100,
                mean_rejections=counts.mean(),
                sd_rejections=counts.std(ddof=1),
                mean_pairwise_jaccard=jaccard,
            )
        ]
    ).to_csv(OUTPUT / "results/mwas_sign_summary.csv", index=False)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument(
        "--stage", choices=["all", "joint", "signs", "splits"], default="all"
    )
    args = ap.parse_args()
    c = args.cache.resolve()
    c.mkdir(parents=True, exist_ok=True)
    (OUTPUT / "results").mkdir(parents=True, exist_ok=True)
    if args.stage in ("all", "signs", "splits"):
        subprocess.run(["Rscript", "--vanilla", str(ROOT / "code/real_seed.R"),
                        str(c), str(ROOT / "data")], check=True)
    if args.stage in ("all", "joint"):
        joint_runs(c, args.workers)
    if args.stage in ("all", "splits"):
        split_counts(c)
    if args.stage in ("all", "signs"):
        sign_runs(c, args.workers)
