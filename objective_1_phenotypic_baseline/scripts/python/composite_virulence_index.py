"""
Calculate the Composite Virulence Index (CVI) for ancestral Candida isolates.

CVI = mean of z-score normalized virulence traits:
  - biofilm_formation (OD570 crystal violet)
  - phospholipase_activity (1 - Pz, where Pz = colony/halo diameter ratio)
  - protease_activity (1 - Pz, same principle)

A higher CVI indicates greater virulence potential.
"""

import argparse
import pandas as pd
import numpy as np
from pathlib import Path


VIRULENCE_TRAITS = ["biofilm_formation", "phospholipase_activity", "protease_activity"]


def normalize_pz(pz_series: pd.Series) -> pd.Series:
    """Convert Pz ratio to activity score (1 - Pz). Lower Pz = more activity."""
    return 1 - pz_series


def zscore(series: pd.Series) -> pd.Series:
    return (series - series.mean()) / series.std()


def calculate_cvi(df: pd.DataFrame) -> pd.DataFrame:
    """
    Compute per-isolate CVI from raw virulence trait measurements.

    Expected columns: isolate_id, species, biofilm_formation,
                      phospholipase_pz, protease_pz
    """
    result = df[["isolate_id", "species"]].copy()

    result["biofilm_formation"] = df["biofilm_formation"]
    result["phospholipase_activity"] = normalize_pz(df["phospholipase_pz"])
    result["protease_activity"] = normalize_pz(df["protease_pz"])

    for trait in VIRULENCE_TRAITS:
        result[f"{trait}_z"] = zscore(result[trait])

    z_cols = [f"{t}_z" for t in VIRULENCE_TRAITS]
    result["CVI"] = result[z_cols].mean(axis=1)

    return result.sort_values("CVI", ascending=False).reset_index(drop=True)


def main():
    parser = argparse.ArgumentParser(description="Calculate Composite Virulence Index (CVI)")
    parser.add_argument("--input", required=True, help="CSV with virulence assay data")
    parser.add_argument("--output", required=True, help="Output CSV path for CVI scores")
    args = parser.parse_args()

    df = pd.read_csv(args.input)
    required_cols = {"isolate_id", "species", "biofilm_formation", "phospholipase_pz", "protease_pz"}
    if not required_cols.issubset(df.columns):
        raise ValueError(f"Input CSV must contain: {required_cols}")

    cvi_df = calculate_cvi(df)

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    cvi_df.to_csv(args.output, index=False)
    print(f"CVI scores saved to {args.output}")
    print(f"\nCVI summary by species:")
    print(cvi_df.groupby("species")["CVI"].describe().round(3))


if __name__ == "__main__":
    main()
