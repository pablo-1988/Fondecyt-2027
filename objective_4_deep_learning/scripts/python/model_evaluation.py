"""
Evaluate pathogenicity prediction model: ROC-AUC, precision-recall, confusion matrix.
"""

import argparse
import pandas as pd
import numpy as np
import torch
import matplotlib.pyplot as plt
from sklearn.metrics import (
    roc_auc_score, average_precision_score, classification_report,
    roc_curve, precision_recall_curve, confusion_matrix
)
from sklearn.preprocessing import StandardScaler
from pathlib import Path

from model_training import MultimodalPathogenicityModel, PHENOTYPIC_COLS, GENOMIC_COLS_PREFIX


def load_model(model_path: str, genomic_dim: int, phenotypic_dim: int) -> MultimodalPathogenicityModel:
    model = MultimodalPathogenicityModel(genomic_dim, phenotypic_dim)
    model.load_state_dict(torch.load(model_path, map_location="cpu"))
    model.eval()
    return model


def main():
    parser = argparse.ArgumentParser(description="Evaluate pathogenicity prediction model")
    parser.add_argument("--features", required=True)
    parser.add_argument("--model", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--figures", default=None)
    args = parser.parse_args()

    df = pd.read_csv(args.features)
    genomic_cols = [c for c in df.columns if c.startswith(GENOMIC_COLS_PREFIX)]
    pheno_cols = [c for c in PHENOTYPIC_COLS if c in df.columns]

    X_geno = StandardScaler().fit_transform(df[genomic_cols].fillna(0).values)
    X_pheno = StandardScaler().fit_transform(df[pheno_cols].fillna(0).values)
    y_true = df["label"].values

    model = load_model(args.model, X_geno.shape[1], X_pheno.shape[1])
    with torch.no_grad():
        y_pred_prob = model(
            torch.FloatTensor(X_geno),
            torch.FloatTensor(X_pheno)
        ).numpy()

    y_pred = (y_pred_prob >= 0.5).astype(int)

    metrics = {
        "ROC_AUC": round(roc_auc_score(y_true, y_pred_prob), 4),
        "Average_Precision": round(average_precision_score(y_true, y_pred_prob), 4),
        "n_samples": len(y_true),
        "n_positive": int(y_true.sum()),
    }

    metrics_df = pd.DataFrame([metrics])
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    metrics_df.to_csv(args.output, index=False)
    print(classification_report(y_true, y_pred, target_names=["non-pathogenic", "pathogenic"]))
    print(f"ROC-AUC: {metrics['ROC_AUC']} | AUPRC: {metrics['Average_Precision']}")

    if args.figures:
        Path(args.figures).mkdir(parents=True, exist_ok=True)
        fig, axes = plt.subplots(1, 2, figsize=(10, 4))

        fpr, tpr, _ = roc_curve(y_true, y_pred_prob)
        axes[0].plot(fpr, tpr, color="steelblue", lw=2, label=f"AUC = {metrics['ROC_AUC']}")
        axes[0].plot([0, 1], [0, 1], "k--", alpha=0.5)
        axes[0].set_xlabel("False Positive Rate")
        axes[0].set_ylabel("True Positive Rate")
        axes[0].set_title("ROC Curve")
        axes[0].legend()

        prec, rec, _ = precision_recall_curve(y_true, y_pred_prob)
        axes[1].plot(rec, prec, color="darkorange", lw=2, label=f"AUPRC = {metrics['Average_Precision']}")
        axes[1].set_xlabel("Recall")
        axes[1].set_ylabel("Precision")
        axes[1].set_title("Precision-Recall Curve")
        axes[1].legend()

        fig.tight_layout()
        fig.savefig(f"{args.figures}/model_evaluation.pdf", dpi=150)
        plt.close(fig)
        print(f"Figures saved to {args.figures}/")


if __name__ == "__main__":
    main()
