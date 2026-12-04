#!/usr/bin/env python
"""Compute SHAP values for the selected QSAR model."""

import argparse
from pathlib import Path

from qsar_pipeline import interpretation


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", default="data")
    parser.add_argument("--results-dir", default="results")
    parser.add_argument("--models-dir", default="models")
    parser.add_argument("--figures-dir", default=None)
    return parser.parse_args()


def main():
    args = parse_args()
    figures_dir = args.figures_dir or str(Path(args.results_dir) / "figures")
    interpretation.run_interpretation(
        data_dir=args.data_dir,
        results_dir=args.results_dir,
        models_dir=args.models_dir,
        figures_dir=figures_dir,
    )


if __name__ == "__main__":
    main()
