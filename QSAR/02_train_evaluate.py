#!/usr/bin/env python
"""Train and evaluate QSAR models on a scaffold split."""

import argparse

from qsar_pipeline import config, modeling


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", default="data")
    parser.add_argument("--results-dir", default="results")
    parser.add_argument("--models-dir", default="models")
    parser.add_argument("--seed", type=int, default=config.SEED)
    parser.add_argument("--cv-folds", type=int, default=config.CV_FOLDS)
    parser.add_argument("--label-threshold", type=float, default=config.LABEL_THRESHOLD)
    parser.add_argument("--ad-threshold", type=float, default=config.AD_THRESHOLD)
    return parser.parse_args()


def main():
    args = parse_args()
    modeling.run_training(
        data_dir=args.data_dir,
        results_dir=args.results_dir,
        models_dir=args.models_dir,
        seed=args.seed,
        cv_folds=args.cv_folds,
        label_threshold=args.label_threshold,
        ad_threshold=args.ad_threshold,
    )


if __name__ == "__main__":
    main()
