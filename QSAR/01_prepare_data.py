#!/usr/bin/env python
"""Prepare a scaffold-split QSAR dataset and ECFP4 features."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from qsar_pipeline import features


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="Input CSV with SMILES and pChEMBL")
    parser.add_argument("--outdir", default="data", help="Output directory")
    parser.add_argument("--id-col", default="Molecule_ChEMBL_ID")
    parser.add_argument("--smiles-col", default="Smiles")
    parser.add_argument("--label-col", default="pChEMBL")
    parser.add_argument("--ic50-col", default="IC50_nM")
    parser.add_argument("--activity-col", default="Activity_Class")
    parser.add_argument("--train-frac", type=float, default=0.8)
    parser.add_argument("--radius", type=int, default=2)
    parser.add_argument("--n-bits", type=int, default=2048)
    parser.add_argument("--use-chirality", action="store_true")
    return parser.parse_args()


def main():
    args = parse_args()
    dataframe = pd.read_csv(
        args.input, encoding="utf-8-sig", keep_default_na=False
    )

    required = [args.id_col, args.smiles_col, args.label_col]
    missing = [column for column in required if column not in dataframe.columns]
    if missing:
        raise SystemExit(f"Missing columns: {missing}")

    rows = []
    invalid = 0
    for _, row in dataframe.iterrows():
        parsed = features.standardize_smiles(row[args.smiles_col])
        if parsed is None:
            invalid += 1
            continue
        mol, canonical = parsed
        rows.append(
            {
                "Molecule_ChEMBL_ID": row[args.id_col],
                "Canonical_Smiles": canonical,
                "Murcko_Scaffold": features.murcko_scaffold(mol),
                "pChEMBL": row[args.label_col],
                "IC50_nM": row[args.ic50_col] if args.ic50_col in dataframe.columns else "",
                "Activity_Class": row[args.activity_col]
                if args.activity_col in dataframe.columns
                else "",
            }
        )

    if not rows:
        raise SystemExit("No valid molecules found")

    dataset = pd.DataFrame(rows)
    dataset["pChEMBL"] = pd.to_numeric(dataset["pChEMBL"], errors="coerce")
    dataset = dataset.dropna(subset=["pChEMBL"]).reset_index(drop=True)
    if len(dataset) < 10:
        raise SystemExit("Too few labelled molecules")

    train_idx, test_idx, _ = features.scaffold_split(
        dataset["Murcko_Scaffold"].tolist(), args.train_frac
    )
    split = np.array(["train"] * len(dataset), dtype=object)
    split[test_idx] = "test"
    dataset["Split"] = split

    ecfp, valid_mask = features.ecfp_matrix(
        dataset["Canonical_Smiles"].tolist(),
        radius=args.radius,
        n_bits=args.n_bits,
        use_chirality=args.use_chirality,
    )
    if not valid_mask.all():
        raise SystemExit("Fingerprint generation failed for a canonical SMILES")

    train_scaffolds = set(dataset.loc[train_idx, "Murcko_Scaffold"])
    test_scaffolds = set(dataset.loc[test_idx, "Murcko_Scaffold"])
    overlap = train_scaffolds & test_scaffolds

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    dataset.to_csv(outdir / "scaffold_split.csv", index=False, encoding="utf-8-sig")

    np.savez_compressed(
        outdir / "ecfp4.npz",
        X=ecfp,
        y=dataset["pChEMBL"].to_numpy(dtype=np.float32),
        ids=dataset["Molecule_ChEMBL_ID"].astype(str).to_numpy(),
        scaffolds=dataset["Murcko_Scaffold"].to_numpy(),
        split=dataset["Split"].to_numpy(),
        train_idx=np.where(dataset["Split"].to_numpy() == "train")[0],
        test_idx=np.where(dataset["Split"].to_numpy() == "test")[0],
        radius=args.radius,
        n_bits=args.n_bits,
        use_chirality=args.use_chirality,
    )

    print(
        f"[data] parsed={len(dataframe)} valid={len(dataset)} invalid={invalid} "
        f"train={len(train_idx)} test={len(test_idx)}"
    )
    print(
        f"[scaffolds] train={len(train_scaffolds)} test={len(test_scaffolds)} "
        f"overlap={len(overlap)}"
    )
    if overlap:
        raise SystemExit("Scaffold leakage detected between train and test")
    print(f"[saved] {outdir / 'scaffold_split.csv'}")
    print(f"[saved] {outdir / 'ecfp4.npz'}")


if __name__ == "__main__":
    main()
