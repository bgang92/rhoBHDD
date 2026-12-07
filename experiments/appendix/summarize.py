"""Build the eight appendix tables from complete repetitions, using their printed R2 numbers."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

# Each list follows the original generating grid (the first coordinate varies fastest).
DESIGNS = {
    "D1": (["a"], [(-2.5,), (-2,), (-1.5,), (-1,), (-0.5,), (0,)], 11000000),
    "D2": (["design"], [("opposite_directions",)], 12000000),
    "D3": (["pi"], [(v,) for v in (0.001, 0.0025, 0.005, 0.0075, 0.01)], 21000000),
    "D4": (["variance"], [(v,) for v in (0.5, 0.75, 1, 1.25, 1.5, 2)], 51000000),
    "D5": (["mu"], [(v,) for v in (2, 2.5, 3, 3.5, 4)], 52000000),
    "D6": (["mu", "pi"], [(mu, pi) for pi in (0.01, 0.02, 0.03)
                           for mu in (4, 4.5, 5, 5.5)], 23000000),
    "D7": (["d"], [(v,) for v in (6, 12, 18, 24, 30, 36)], 24000000),
}
MIXTURE_METHODS = {"BH_two_sided", "BH_one_sided", "Gaussian_split_Storey", "Gaussian_known_pi", "Oracle"}


def load_records(folder, table, kind="replicates"):
    packed = folder / f"{table}_{kind}.csv.gz"
    if packed.is_file():
        return pd.read_csv(packed)
    if table == "D2":
        return pd.read_csv(folder / table / f"asymmetric_mixture_{kind}.csv")
    pattern = "splits_*.csv" if kind == "splits" else "dataset_*.csv"
    files = sorted((folder / table).glob(pattern))
    if not files:
        raise ValueError(f"Missing {table} {kind} in {folder}")
    return pd.concat((pd.read_csv(p) for p in files), ignore_index=True)


def count_check(d):
    numbers = d[["n_signal", "rejections", "V", "S"]]
    if (numbers.isna().any().any() or (numbers % 1 != 0).any().any()
            or (numbers < 0).any().any() or (numbers > 5000).any().any()
            or not (d.rejections == d.V + d.S).all() or not (d.S <= d.n_signal).all()
            or not (d.V <= 5000 - d.n_signal).all()):
        raise ValueError("Invalid rejection or truth counts")


def stability(folder):
    d = load_records(folder, "D8")
    s = load_records(folder, "D8", "splits")
    count_check(s)
    keys = ["grid_id", "method"]
    expected = pd.MultiIndex.from_product([range(1, 101), ["BH", "rhoBH.DD", "rhoBH.OR"]], names=keys)
    if not d.set_index(keys, verify_integrity=True).index.sort_values().equals(expected):
        raise ValueError("D.8 requires 100 datasets, each with three methods")
    if not (d.seed == 55000000 + d.grid_id * 100 + d.dataset).all():
        raise ValueError("Unexpected D.8 dataset seed")
    k = [*keys, "split"]
    split_keys = pd.MultiIndex.from_product([range(1, 101), ["BH", "rhoBH.DD", "rhoBH.OR"], range(1, 101)], names=k)
    if not s.set_index(k, verify_integrity=True).index.sort_values().equals(split_keys):
        raise ValueError("Missing D.8 split")
    if not (s.split_seed == 55000000 + s.grid_id * 1000 + s.split).all():
        raise ValueError("Unexpected D.8 split seed")
    s["fdp"] = s.V / s.rejections.clip(lower=1)
    s["power"] = s.S / s.n_signal.clip(lower=1)
    np.testing.assert_allclose(s.groupby(keys)[["fdp", "power"]].mean(),
                               d.set_index(keys).sort_index()[["fdp", "power"]], atol=1e-12)
    return d.groupby(["setting", "parameter", "method"], as_index=False).agg(
        datasets=("grid_id", "size"), fdr=("fdp", "mean"), power=("power", "mean"),
        jaccard_mean=("jaccard_mean", "mean"), jaccard_sd=("jaccard_sd", "mean"))


def summarize(folder, table):
    if table == "D8":
        return stability(folder)
    cols, settings, base = DESIGNS[table]
    d = load_records(folder, table)
    methods = MIXTURE_METHODS if table == "D2" else {
        "BH", "rhoBH.OR", "rhoBH" if table in ("D1", "D4") else "rhoBH.DD"}
    index = d.set_index([*cols, "rep", "method"], verify_integrity=True).index
    expected = pd.MultiIndex.from_tuples([(*s, i, m) for s in settings
                                          for i in range(1, 1001) for m in methods], names=index.names)
    if not index.sort_values().equals(expected.sort_values()):
        raise ValueError(f"{table} is missing a setting, repetition, or method")
    setting_numbers = {s: i for i, s in enumerate(settings, 1)}
    setting_id = np.array([setting_numbers[tuple(row)] for row in d[cols].to_numpy()])
    if not (d.seed == base + 101 * d.rep + (13 if table == "D2" else setting_id)).all():
        raise ValueError(f"{table} seed mismatch")
    count_check(d)
    np.testing.assert_allclose(d.fdp, d.V / d.rejections.clip(lower=1), atol=1e-12)
    np.testing.assert_allclose(d.power, d.S / d.n_signal.clip(lower=1), atol=1e-12)
    metrics = dict(n=("rep", "size"), fdr=("fdp", "mean"), power=("power", "mean"),
                   mean_R=("rejections", "mean"), total_V=("V", "sum"), total_R=("rejections", "sum"),
                   sd_fdp=("fdp", "std"))
    if table in ("D3", "D5", "D6", "D7"):
        metrics.update(mean_pi_hat=("pi_hat", "mean"), sd_pi_hat=("pi_hat", "std"))
    out = d.groupby([*cols, "method"], as_index=False).agg(**metrics)
    out["mfdr"] = out.total_V.div(out.total_R.where(out.total_R > 0))
    if table == "D6":
        out["pi_hat_bias"] = out.mean_pi_hat - out.pi
    if table == "D3":
        out["expected_training_nonnulls"] = 2500 * out.pi
    if table == "D7":
        out = out.merge(d.groupby([*cols, "method"], as_index=False)[["pi_hat_mean", "pi_true_mean"]].mean(),
                        validate="one_to_one")
    return out


def write_tables(source, output, tables):
    output.mkdir(parents=True, exist_ok=True)
    for table in tables:
        result = summarize(source, table)
        result.to_csv(output / f"Table_{table}.csv", index=False)
        if table == "D2":
            pairs = load_records(source, table, "paired").sort_values("rep")
            np.testing.assert_array_equal(pairs.rep, range(1, 1001))
            np.testing.assert_array_equal(pairs.seed, 12000000 + 101 * pairs.rep + 13)
            pd.DataFrame([dict(mean_rank_correlation=pairs.spearman.mean(),
                               mean_power_difference=pairs.oracle_minus_gaussian_power.mean(),
                               mean_gaussian_BH_correlation=pairs.gaussian_bh_two_sided_spearman.mean())]
                         ).to_csv(output / "D2_rank_comparison.csv", index=False)
        print(f"Table {table[0]}.{table[1:]}: {len(result)} verified setting-by-method rows.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("tables", nargs="*", default=[])
    args = parser.parse_args()
    write_tables(args.source, args.output, args.tables or [f"D{k}" for k in range(1, 9)])
