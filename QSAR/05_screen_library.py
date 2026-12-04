#!/usr/bin/env python
"""Screen an SDF library with a trained QSAR model."""

import argparse
import json
import os
from pathlib import Path

import joblib
import numpy as np

from qsar_pipeline import screening


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--zip", required=True, help="ZIP archive containing an SDF file")
    parser.add_argument("--output", default="screening/predictions.csv")
    parser.add_argument("--models-dir", default="models")
    parser.add_argument("--workers", type=int, default=max(1, min(64, os.cpu_count() or 1)))
    parser.add_argument("--chunk-size", type=int, default=5000)
    parser.add_argument("--limit", type=int, default=0, help="0 means all records")
    parser.add_argument("--top-n", type=int, default=10000)
    parser.add_argument("--min-heavy-atoms", type=int, default=15)
    parser.add_argument("--max-heavy-atoms", type=int, default=45)
    parser.add_argument("--min-logp", type=float, default=-1.0)
    parser.add_argument("--max-logp", type=float, default=6.0)
    parser.add_argument("--max-psa", type=float, default=150.0)
    return parser.parse_args()


def main():
    args = parse_args()
    models_dir = Path(args.models_dir)
    with open(models_dir / "feature_config.json", encoding="utf-8") as handle:
        feature_config = json.load(handle)
    model = joblib.load(models_dir / "best_model.joblib")
    ad_reference = np.load(models_dir / "ad_reference_ecfp4.npy", allow_pickle=True)

    filters = {
        "min_ha": args.min_heavy_atoms,
        "max_ha": args.max_heavy_atoms,
        "min_logp": args.min_logp,
        "max_logp": args.max_logp,
        "max_psa": args.max_psa,
    }

    screening.screen_library(
        zip_path=args.zip,
        output_path=args.output,
        feature_config=feature_config,
        model=model,
        ad_reference=ad_reference,
        workers=args.workers,
        chunk_size=args.chunk_size,
        limit=args.limit,
        top_n=args.top_n,
        filters=filters,
    )


if __name__ == "__main__":
    main()
