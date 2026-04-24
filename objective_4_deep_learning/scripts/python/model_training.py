"""
Train multimodal deep learning model for pathogenicity prediction.

Architecture: two separate encoders (genomic + phenotypic) with late fusion.
Training: 5-fold stratified cross-validation, early stopping, Adam optimizer.
"""

import argparse
import pandas as pd
import numpy as np
import torch
import torch.nn as nn
from torch.utils.data import Dataset, DataLoader
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler
from pathlib import Path


PHENOTYPIC_COLS = ["CVI", "T_opt", "r_max", "thermal_breadth", "CAI"]
GENOMIC_COLS_PREFIX = "delta_"


class CandidaDataset(Dataset):
    def __init__(self, genomic: np.ndarray, phenotypic: np.ndarray, labels: np.ndarray):
        self.genomic = torch.FloatTensor(genomic)
        self.phenotypic = torch.FloatTensor(phenotypic)
        self.labels = torch.FloatTensor(labels)

    def __len__(self):
        return len(self.labels)

    def __getitem__(self, idx):
        return self.genomic[idx], self.phenotypic[idx], self.labels[idx]


class MultimodalPathogenicityModel(nn.Module):
    def __init__(self, genomic_dim: int, phenotypic_dim: int, hidden_dim: int = 64):
        super().__init__()
        self.genomic_encoder = nn.Sequential(
            nn.Linear(genomic_dim, hidden_dim),
            nn.ReLU(),
            nn.Dropout(0.3),
            nn.Linear(hidden_dim, hidden_dim // 2),
            nn.ReLU(),
        )
        self.phenotypic_encoder = nn.Sequential(
            nn.Linear(phenotypic_dim, hidden_dim),
            nn.ReLU(),
            nn.Dropout(0.3),
            nn.Linear(hidden_dim, hidden_dim // 2),
            nn.ReLU(),
        )
        fusion_dim = hidden_dim
        self.fusion = nn.Sequential(
            nn.Linear(fusion_dim, hidden_dim // 2),
            nn.ReLU(),
            nn.Dropout(0.2),
            nn.Linear(hidden_dim // 2, 1),
            nn.Sigmoid(),
        )

    def forward(self, genomic, phenotypic):
        g = self.genomic_encoder(genomic)
        p = self.phenotypic_encoder(phenotypic)
        fused = torch.cat([g, p], dim=1)
        return self.fusion(fused).squeeze(1)


def train_fold(model, train_loader, val_loader, epochs=100, patience=10, lr=1e-3):
    optimizer = torch.optim.Adam(model.parameters(), lr=lr, weight_decay=1e-4)
    criterion = nn.BCELoss()
    best_val_loss = float("inf")
    patience_counter = 0
    best_state = None

    for epoch in range(epochs):
        model.train()
        for geno, pheno, labels in train_loader:
            optimizer.zero_grad()
            preds = model(geno, pheno)
            loss = criterion(preds, labels)
            loss.backward()
            optimizer.step()

        model.eval()
        val_losses = []
        with torch.no_grad():
            for geno, pheno, labels in val_loader:
                preds = model(geno, pheno)
                val_losses.append(criterion(preds, labels).item())
        val_loss = np.mean(val_losses)

        if val_loss < best_val_loss:
            best_val_loss = val_loss
            best_state = {k: v.clone() for k, v in model.state_dict().items()}
            patience_counter = 0
        else:
            patience_counter += 1
            if patience_counter >= patience:
                break

    model.load_state_dict(best_state)
    return model, best_val_loss


def main():
    parser = argparse.ArgumentParser(description="Train multimodal pathogenicity prediction model")
    parser.add_argument("--features", required=True, help="Feature matrix CSV from feature_engineering.py")
    parser.add_argument("--output", required=True, help="Directory to save model checkpoints")
    parser.add_argument("--folds", type=int, default=5)
    parser.add_argument("--epochs", type=int, default=100)
    parser.add_argument("--batch-size", type=int, default=16)
    args = parser.parse_args()

    df = pd.read_csv(args.features)
    genomic_cols = [c for c in df.columns if c.startswith(GENOMIC_COLS_PREFIX)]
    pheno_cols = [c for c in PHENOTYPIC_COLS if c in df.columns]

    X_geno = df[genomic_cols].fillna(0).values
    X_pheno = df[pheno_cols].fillna(0).values
    y = df["label"].values

    scaler_g = StandardScaler().fit(X_geno)
    scaler_p = StandardScaler().fit(X_pheno)
    X_geno = scaler_g.transform(X_geno)
    X_pheno = scaler_p.transform(X_pheno)

    Path(args.output).mkdir(parents=True, exist_ok=True)

    skf = StratifiedKFold(n_splits=args.folds, shuffle=True, random_state=42)
    fold_losses = []

    for fold, (train_idx, val_idx) in enumerate(skf.split(X_geno, y)):
        model = MultimodalPathogenicityModel(X_geno.shape[1], X_pheno.shape[1])
        train_ds = CandidaDataset(X_geno[train_idx], X_pheno[train_idx], y[train_idx])
        val_ds = CandidaDataset(X_geno[val_idx], X_pheno[val_idx], y[val_idx])
        train_loader = DataLoader(train_ds, batch_size=args.batch_size, shuffle=True)
        val_loader = DataLoader(val_ds, batch_size=args.batch_size)

        model, val_loss = train_fold(model, train_loader, val_loader, epochs=args.epochs)
        torch.save(model.state_dict(), f"{args.output}/model_fold{fold+1}.pt")
        fold_losses.append(val_loss)
        print(f"Fold {fold+1}/{args.folds} — val_loss: {val_loss:.4f}")

    print(f"\nMean val loss: {np.mean(fold_losses):.4f} ± {np.std(fold_losses):.4f}")

    best_fold = np.argmin(fold_losses) + 1
    import shutil
    shutil.copy(f"{args.output}/model_fold{best_fold}.pt", f"{args.output}/best_model.pt")
    print(f"Best model (fold {best_fold}) saved as best_model.pt")


if __name__ == "__main__":
    main()
