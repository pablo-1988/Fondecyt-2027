"""
Build multimodal feature matrix integrating Objectives 1-3 outputs.

Outputs a single CSV with one row per sample (isolate × generation),
containing genomic and phenotypic features for model training.
"""

import argparse
import pandas as pd
import numpy as np
from pathlib import Path
from sklearn.preprocessing import StandardScaler


PHENOTYPIC_FEATURES = [
    "CVI", "T_opt", "r_max", "thermal_breadth", "T_min", "T_max",
]

CAI_FEATURES = ["CAI", "delta_T_opt", "delta_r_max", "delta_CVI"]


def load_and_merge(cvi_path, tpc_path, cai_path, convergent_path) -> pd.DataFrame:
    cvi = pd.read_csv(cvi_path)[["isolate_id", "species", "CVI"]]
    tpc = pd.read_csv(tpc_path)[["isolate_id", "T_opt", "r_max", "thermal_breadth", "T_min", "T_max"]]
    cai = pd.read_csv(cai_path)[["line_id", "species", "regime", "generation", "CAI"] +
                                 [c for c in pd.read_csv(cai_path).columns if c.startswith("delta_")]]
    convergent = pd.read_csv(convergent_path)

    # Pivot convergent gene allele frequencies as binary features
    gene_features = (
        convergent[["gene_id", "n_lines"]]
        .set_index("gene_id")
        .T.reset_index(drop=True)
    )

    phenotypic = cvi.merge(tpc, on="isolate_id")
    merged = cai.merge(
        phenotypic.groupby("species")[PHENOTYPIC_FEATURES].mean().reset_index(),
        on="species", how="left"
    )

    return merged


def add_labels(df: pd.DataFrame, cvi_threshold: float = 0.5, cai_threshold: float = 0.5) -> pd.DataFrame:
    """Assign pathogenicity label: 1 if CVI > threshold AND CAI at gen1000 > threshold."""
    gen1000 = df[df["generation"] == 1000].copy()
    gen1000["label"] = ((gen1000["CVI"] > cvi_threshold) & (gen1000["CAI"] > cai_threshold)).astype(int)
    return gen1000


def main():
    parser = argparse.ArgumentParser(description="Build feature matrix for DL model")
    parser.add_argument("--cvi", required=True)
    parser.add_argument("--tpc", required=True)
    parser.add_argument("--cai", required=True)
    parser.add_argument("--convergent", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--cvi-threshold", type=float, default=0.5)
    parser.add_argument("--cai-threshold", type=float, default=0.5)
    args = parser.parse_args()

    merged = load_and_merge(args.cvi, args.tpc, args.cai, args.convergent)
    labeled = add_labels(merged, args.cvi_threshold, args.cai_threshold)

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    labeled.to_csv(args.output, index=False)

    n_pos = labeled["label"].sum()
    print(f"Feature matrix: {len(labeled)} samples, {labeled.shape[1]} features")
    print(f"Labels: {n_pos} pathogenic ({n_pos/len(labeled)*100:.1f}%), {len(labeled)-n_pos} non-pathogenic")


if __name__ == "__main__":
    main()
