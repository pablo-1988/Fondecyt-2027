"""
Calculate the Composite Adaptation Index (CAI) for evolved Candida lines.

CAI = mean of z-score normalized delta values across all phenotypic traits:
  delta = evolved_value - ancestral_value (per isolate/trait)

Traits: T_opt, r_max, thermal_breadth, CVI, biofilm_formation,
        phospholipase_activity, protease_activity, MIC_fluconazole

A higher CAI indicates greater cumulative phenotypic adaptation.
Computed per evolution line per checkpoint (generations 0, 200, 400, 600, 800, 1000).
"""

import argparse
import pandas as pd
import numpy as np
from pathlib import Path


ADAPTIVE_TRAITS = [
    "delta_T_opt",
    "delta_r_max",
    "delta_thermal_breadth",
    "delta_CVI",
    "delta_biofilm",
    "delta_phospholipase",
    "delta_protease",
    "delta_MIC_fluconazole",
]


def zscore(series: pd.Series) -> pd.Series:
    std = series.std()
    if std == 0:
        return pd.Series(np.zeros(len(series)), index=series.index)
    return (series - series.mean()) / std


def compute_deltas(ancestral: pd.DataFrame, evolved: pd.DataFrame) -> pd.DataFrame:
    """Merge ancestral and evolved phenotypes and compute delta values."""
    trait_cols = ["T_opt", "r_max", "thermal_breadth", "CVI",
                  "biofilm_formation", "phospholipase_activity",
                  "protease_activity", "MIC_fluconazole"]

    anc = ancestral[["species"] + trait_cols].groupby("species").mean().reset_index()
    merged = evolved.merge(anc, on="species", suffixes=("_evolved", "_ancestral"))

    for trait in trait_cols:
        merged[f"delta_{trait}"] = merged[f"{trait}_evolved"] - merged[f"{trait}_ancestral"]

    return merged


def calculate_cai(deltas: pd.DataFrame) -> pd.DataFrame:
    for trait in ADAPTIVE_TRAITS:
        if trait in deltas.columns:
            deltas[f"{trait}_z"] = zscore(deltas[trait])

    z_cols = [f"{t}_z" for t in ADAPTIVE_TRAITS if f"{t}_z" in deltas.columns]
    deltas["CAI"] = deltas[z_cols].mean(axis=1)

    return deltas


def main():
    parser = argparse.ArgumentParser(description="Calculate Composite Adaptation Index (CAI)")
    parser.add_argument("--ancestral", required=True, help="Ancestral phenotype CSV (from Objective 1)")
    parser.add_argument("--evolved", required=True, help="Evolved phenotype CSV with generation column")
    parser.add_argument("--output", required=True, help="Output CSV path for CAI scores")
    args = parser.parse_args()

    ancestral = pd.read_csv(args.ancestral)
    evolved = pd.read_csv(args.evolved)

    required_evolved = {"line_id", "species", "regime", "generation", "replicate"}
    if not required_evolved.issubset(evolved.columns):
        raise ValueError(f"Evolved CSV must contain: {required_evolved}")

    results = []
    for generation, gen_group in evolved.groupby("generation"):
        deltas = compute_deltas(ancestral, gen_group)
        cai = calculate_cai(deltas)
        results.append(cai)

    output_df = pd.concat(results, ignore_index=True)
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    output_df.to_csv(args.output, index=False)
    print(f"CAI scores saved to {args.output} ({len(output_df)} rows)")

    print("\nCAI summary by regime and generation:")
    print(output_df.groupby(["regime", "generation"])["CAI"].mean().round(3).to_string())


if __name__ == "__main__":
    main()
