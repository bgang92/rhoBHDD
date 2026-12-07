"""Reproduce figures and tables in the manuscript. Run 'python reproduce.py --help' for commands."""
import argparse
import hashlib
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
CODE = ROOT / "experiments/main/code"
APPENDIX = ROOT / "experiments/appendix"
GRIDS = {"D1": 6000, "D2": 1000, "D3": 5000, "D4": 6000, "D5": 5000,
         "D6": 12000, "D7": 6000, "D8": 100}


def checked_manifest():
    for line in (ROOT / "reference/SHA256SUMS").read_text().splitlines():
        digest, name = line.split("  ", 1)
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Checksum mismatch for {name}")


def run(args):
    if args.workers < 1:
        raise ValueError("--workers must be positive")
    output = args.output.resolve()
    if args.command == "tables":
        output = output / "from-records"
    env = {**os.environ, "RHOBHDD_OUTPUT": str(output), "PYTHONDONTWRITEBYTECODE": "1",
           "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1", "VECLIB_MAXIMUM_THREADS": "1",
           "MKL_NUM_THREADS": "1", "NUMBA_NUM_THREADS": "1"}
    env.setdefault("MPLCONFIGDIR", str(output / "matplotlib-cache"))

    def call(*cmd):
        subprocess.run([str(c) for c in cmd], cwd=ROOT, env=env, check=True)
    def py(file, *argv):
        call(sys.executable, file, *argv)

    checked_manifest()
    if args.command == "verify":
        print("All reference records and the MWAS input match their SHA-256 checksums.")
        return
    if args.command == "smoke":
        py(CODE / "check.py", "smoke")
        return
    cache = output / "main/cache"
    results = output / "main/results"
    tables = list(GRIDS) if args.table is None else [args.table]
    if args.command in ("simulations", "mwas", "tables", "all"):
        results.mkdir(parents=True, exist_ok=True)
    if args.command == "tables":
        py(CODE / "check.py", "records")
        py(CODE / "render.py", "all")
        py(CODE / "check.py", "check-all")
        py(APPENDIX / "summarize.py", ROOT / "reference/appendix", output / "appendix", *tables)
        print(f"Tables and figure from checked records: {output}")
        return
    if args.command in ("simulations", "all"):
        for file in ("run_simulations.py", "run_camt.py"):
            py(CODE / file, "--workers", args.workers, "--cache", cache / "simulation")
        py(CODE / "summarize.py", "--cache", cache / "simulation")
        py(CODE / "render.py", "simulation")
        py(CODE / "check.py", "check-simulations")
    if args.command in ("mwas", "all"):
        py(CODE / "run_real.py", "--workers", args.workers, "--cache", cache / "mwas")
        py(CODE / "render.py", "mwas")
        py(CODE / "check.py", "check-mwas")
    if args.command in ("appendix", "all"):
        dest = output / "appendix"
        for table in tables:
            if table == "D2":
                call("Rscript", "--vanilla", APPENDIX / "D2_asymmetric.R", dest / table, args.workers)
            else:
                n = GRIDS[table]
                chunk = max(1, min(100, (n + args.workers - 1) // args.workers))
                def run_chunk(first):
                    call("Rscript", "--vanilla", APPENDIX / "run.R", table,
                         first, min(first + chunk - 1, n), dest)
                with ThreadPoolExecutor(max_workers=args.workers) as pool:
                    list(pool.map(run_chunk, range(1, n + 1, chunk)))
            py(APPENDIX / "summarize.py", dest, dest / "tables", table)
    if args.command == "all":
        py(CODE / "render.py", "all")
    print(f"Fresh results: {output}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=["verify", "tables", "smoke", "simulations", "mwas", "appendix", "all"])
    parser.add_argument("--workers", type=int, default=1, help="parallel workers for new fits")
    parser.add_argument("--table", choices=list(GRIDS), help="select an appendix table, e.g. D6")
    parser.add_argument("--output", type=Path, default=ROOT / "output", help="writable output directory")
    args = parser.parse_args()
    if args.table and args.command not in ("appendix", "tables"):
        parser.error("--table applies to appendix or tables")
    run(args)
