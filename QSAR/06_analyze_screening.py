#!/usr/bin/env python
"""Summarise screening output and build a scaffold-diverse hit table."""

import argparse

from qsar_pipeline import config, screening


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", default="screening/predictions.csv")
    parser.add_argument("--split-file", default="data/scaffold_split.csv")
    parser.add_argument("--outdir", default="screening")
    parser.add_argument("--top-n", type=int, default=100)
    parser.add_argument("--library-total", type=int, default=0)
    parser.add_argument("--label-threshold", type=float, default=config.LABEL_THRESHOLD)
    return parser.parse_args()


def main():
    args = parse_args()
    screening.analyze_screening(
        input_csv=args.input,
        split_csv=args.split_file,
        outdir=args.outdir,
        top_n=args.top_n,
        library_total=args.library_total or None,
        label_threshold=args.label_threshold,
    )


if __name__ == "__main__":
    main()
