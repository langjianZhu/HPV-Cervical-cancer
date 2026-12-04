#!/usr/bin/env python
"""Predict pChEMBL and applicability-domain status for new molecules."""

import argparse
import json
from pathlib import Path

import joblib
import numpy as np
import pandas as pd

from qsar_pipeline import prediction


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="CSV with a SMILES column")
    parser.add_argument("--output", default="predictions.csv")
    parser.add_argument("--models-dir", default="models")
    parser.add_argument("--smiles-col", default=None)
    return parser.parse_args()


def main():
    args = parse_args()
    dataframe = pd.read_csv(
        args.input, encoding="utf-8-sig", keep_default_na=False
    )

    models_dir = Path(args.models_dir)
    with open(models_dir / "feature_config.json", encoding="utf-8") as handle:
        feature_config = json.load(handle)
    model = joblib.load(models_dir / "best_model.joblib")
    ad_reference = np.load(models_dir / "ad_reference_ecfp4.npy", allow_pickle=True)

    smiles_column = prediction.detect_smiles_column(dataframe, args.smiles_col)
    output = prediction.predict_dataframe(
        dataframe, smiles_column, feature_config, model, ad_reference
    )
    output.to_csv(args.output, index=False, encoding="utf-8-sig")

    n_valid = int(output["Predicted_pChEMBL"].notna().sum())
    n_active = int((output["Predicted_Class"] == "Active").sum())
    n_in_ad = int((output["In_AD"] == "Yes").sum())
    print(
        f"[predict] valid={n_valid}/{len(output)} active={n_active} "
        f"in_AD={n_in_ad} -> {args.output}"
    )


if __name__ == "__main__":
    main()
