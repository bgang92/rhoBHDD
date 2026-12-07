"""Run the CAMT comparator on the same generated observations as the other methods."""
import argparse
import subprocess
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import ndtr
from design import ROOT, REPS, cells, generate


def batch(task):
    cell, first, last, cache = task
    target = cache / f"camt_ref_{cell.id:02}_{first:03}_{last:03}.csv"
    if target.exists():
        return
    with tempfile.TemporaryDirectory() as tmp:
        paths = []
        for rep in range(first, last + 1):
            x, truth, _, _, s1, s2, _ = generate(cell, rep)
            data = np.array([2 * ndtr(-abs(x)), s1, s2, truth], dtype="<f8")
            path = Path(tmp) / f"{cell.id:02}_{rep:03}.bin"
            data.tofile(path)
            paths.append(str(path))
        result = target.with_suffix(".part")
        subprocess.run(
            [
                "Rscript",
                "--vanilla",
                str(ROOT / "code/camt_batch.R"),
                str(ROOT / "code"),
                str(result),
                *paths,
            ],
            check=True,
        )
        result.replace(target)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--cache", type=Path, required=True)
    args = ap.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    # Start the more expensive spline fits first to keep workers busy through the end.
    jobs = [
        (cell, i, i + 9, args.cache) for cell in reversed(cells()) for i in range(1, REPS + 1, 10)
    ]
    with ProcessPoolExecutor(args.workers) as pool:
        for k, _ in enumerate(pool.map(batch, jobs)):
            if (k + 1) % 10 == 0:
                print(f"CAMT: {10*(k+1)}/3000", flush=True)
    frames = [
        pd.read_csv(args.cache / f"camt_ref_{c.id:02}_{f:03}_{l:03}.csv") for c, f, l, _ in jobs
    ]
    destination = args.cache / "camt_replicates.csv"
    pd.concat(frames).to_csv(destination, index=False)
