"""Reproduce the NA12878 chr21 filter benchmark from pinned upstream data."""

import argparse
from pathlib import Path

from .benchmark import analyze
from .data import prepare
from .report import plot_errors, plot_grid, write_tables
from .variants import Benchmark


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--inputs", type=Path, default=Path("inputs"), help="Verified data cache")
    cli.add_argument("--offline", action="store_true", help="Disable input downloads")
    cli.add_argument("--out", type=Path, default=Path("results"))
    args = cli.parse_args()
    prepare(args.inputs, offline=args.offline)
    results = analyze(Benchmark.read(args.inputs))
    args.out.mkdir(parents=True, exist_ok=True)
    write_tables(results, args.out)
    plot_errors(results, args.out)
    plot_grid(results, args.out)
    for row in results["metrics"]:
        if row["split"] == "holdout":
            print(f"{row['policy']:>8}   precision {row['precision']:.3%}   "
                  f"recall {row['recall']:.3%}   FP {row['fp']:3}   FN {row['fn']:4}")
    print(f"Aggregate results written to {args.out}")


if __name__ == "__main__":
    main()
