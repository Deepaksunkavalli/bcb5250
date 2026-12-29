"""Run with python -m ad_gwas from the project root."""

import argparse
from pathlib import Path

from .analysis import analyze
from .figures import scatter, sensitivity_plot
from .sources import load_inputs


def main():
    cli = argparse.ArgumentParser(description="Reproduce the Alzheimer’s biomarker sensitivity analysis.")
    cli.add_argument("--inputs", type=Path, default=Path("inputs"), help="Cache directory")
    cli.add_argument("--out", type=Path, default=Path("results"), help="Output directory")
    cli.add_argument("--offline", action="store_true", help="Require verified local inputs")
    args = cli.parse_args()
    panel, results = analyze(load_inputs(args.inputs, args.offline))
    args.out.mkdir(parents=True, exist_ok=True)
    for name, frame in results.items():
        frame.to_csv(args.out / f"{name}.csv", index=False, float_format="%.9f", lineterminator="\n")
    scatter(panel, results["comparisons"], args.out)
    sensitivity_plot(results["sensitivity"], args.out)
    print(results["comparisons"].round(4).to_string(index=False))
    print(f"Saved four tables and two figures to {args.out}")


if __name__ == "__main__":
    main()
