# Objective 4: Deep Learning Model for Pathogenicity Prediction

## Goal

Build a multimodal deep learning model that integrates genomic features (SNPs, SVs, convergent genes) and phenotypic features (CVI, CAI, TPC parameters) to predict the probability of pathogenic trait acquisition in environmental *Candida* isolates.

## Model Architecture

**Input features:**
- Genomic: allele frequencies of convergent genes, SV presence/absence, aneuploidy scores
- Phenotypic: CVI, CAI at each checkpoint, TPC parameters (T_opt, r_max, thermal breadth)
- Metadata: species, selective regime, generation

**Architecture:** Multimodal neural network with separate encoders for genomic and phenotypic modalities, late fusion, and binary classification head (pathogenic / non-pathogenic).

## Pipeline

```
feature_engineering.py       → feature_matrix.csv
    ↓
model_training.py            → models/best_model.pt
    ↓
model_evaluation.py          → results/evaluation_metrics.csv
    ↓
pathogenicity_prediction.py  → results/pathogenicity_scores.csv
```

## Running

```bash
# 1. Build feature matrix from Objectives 1-3
python scripts/python/feature_engineering.py \
    --cvi ../objective_1_phenotypic_baseline/results/tables/cvi_scores.csv \
    --tpc ../objective_1_phenotypic_baseline/results/tables/tpc_parameters.csv \
    --cai ../objective_2_experimental_evolution/results/tables/cai_scores.csv \
    --convergent ../objective_3_genomic_analysis/results/variants/convergent_genes.csv \
    --output data/processed/feature_matrix.csv

# 2. Train model
python scripts/python/model_training.py \
    --features data/processed/feature_matrix.csv \
    --output models/

# 3. Evaluate model
python scripts/python/model_evaluation.py \
    --features data/processed/feature_matrix.csv \
    --model models/best_model.pt \
    --output results/evaluation_metrics.csv

# 4. Predict pathogenicity for new isolates
python scripts/python/pathogenicity_prediction.py \
    --input data/processed/new_isolates_features.csv \
    --model models/best_model.pt \
    --output results/pathogenicity_scores.csv
```
