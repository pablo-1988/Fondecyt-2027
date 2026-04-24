"""
Apply trained model to predict pathogenicity probability for new isolates.
"""

import argparse
import pandas as pd
import numpy as np
import torch
from sklearn.preprocessing import StandardScaler
from pathlib import Path

from model_training import MultimodalPathogenicityModel, PHENOTYPIC_COLS, GENOMIC_COLS_PREFIX


def main():
    parser = argparse.ArgumentParser(description="Predict pathogenicity probability for new isolates")
    parser.add_argument("--input", required=True, help="Feature CSV for new isolates")
    parser.add_argument("--model", required=True, help="Trained model .pt file")
    parser.add_argument("--training-features", required=True,
                        help="Training feature matrix (for scaler fitting)")
    parser.add_argument("--output", required=True, help="Output CSV with predictions")
    parser.add_argument("--threshold", type=float, default=0.5,
                        help="Probability threshold for pathogenic classification (default: 0.5)")
    args = parser.parse_args()

    train_df = pd.read_csv(args.training_features)
    new_df = pd.read_csv(args.input)

    genomic_cols = [c for c in train_df.columns if c.startswith(GENOMIC_COLS_PREFIX)]
    pheno_cols = [c for c in PHENOTYPIC_COLS if c in train_df.columns]

    scaler_g = StandardScaler().fit(train_df[genomic_cols].fillna(0).values)
    scaler_p = StandardScaler().fit(train_df[pheno_cols].fillna(0).values)

    X_geno = scaler_g.transform(new_df[genomic_cols].fillna(0).values)
    X_pheno = scaler_p.transform(new_df[pheno_cols].fillna(0).values)

    model = MultimodalPathogenicityModel(X_geno.shape[1], X_pheno.shape[1])
    model.load_state_dict(torch.load(args.model, map_location="cpu"))
    model.eval()

    with torch.no_grad():
        probs = model(torch.FloatTensor(X_geno), torch.FloatTensor(X_pheno)).numpy()

    results = new_df[["isolate_id", "species"] if "isolate_id" in new_df.columns else []].copy()
    results["pathogenicity_probability"] = np.round(probs, 4)
    results["predicted_class"] = (probs >= args.threshold).astype(int)
    results["predicted_label"] = results["predicted_class"].map({0: "non-pathogenic", 1: "pathogenic"})

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    results.to_csv(args.output, index=False)

    n_path = results["predicted_class"].sum()
    print(f"Predictions complete: {n_path}/{len(results)} isolates classified as pathogenic")
    print(f"Results saved to {args.output}")


if __name__ == "__main__":
    main()
