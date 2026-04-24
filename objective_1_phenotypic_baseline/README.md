# Objective 1: Phenotypic Baseline of Ancestral Patagonian *Candida* Isolates

## Goal

Establish a comprehensive phenotypic atlas for ancestral isolates of four Patagonian *Candida* species:
- *C. sake*
- *C. railenensis*
- *C. boleticola*
- *C. parapsilosis*

This baseline is the reference point for measuring adaptation in Objective 2.

## Key Outputs

| Output | Description | Script |
|--------|-------------|--------|
| Thermal Performance Curves (TPC) | Growth rate vs. temperature curves fitted with Eppley model | `scripts/python/thermal_performance_curves.py` |
| Composite Virulence Index (CVI) | Normalized composite score of biofilm, phospholipase, protease | `scripts/python/composite_virulence_index.py` |
| Antifungal MIC profiles | MIC values for 4 antifungals as continuous variables | `scripts/R/statistical_comparisons.R` |
| Phenotypic atlas figures | Publication-ready figures | `scripts/R/phenotypic_atlas_figures.R` |

## Data

- Raw growth data from plate reader / Growth Profiler placed in `data/raw/` (excluded from Git)
- Processed summary tables saved to `data/processed/` (excluded from Git)
- `data/metadata/isolate_manifest.csv` — anonymous isolate IDs, species, collection site

## Running the Analysis

```bash
# 1. Preprocess plate reader data
bash scripts/bash/plate_reader_preprocessing.sh data/raw/ data/processed/

# 2. Fit thermal performance curves
python scripts/python/thermal_performance_curves.py \
    --input data/processed/growth_curves.csv \
    --output results/tables/tpc_parameters.csv

# 3. Calculate Composite Virulence Index
python scripts/python/composite_virulence_index.py \
    --input data/processed/virulence_assays.csv \
    --output results/tables/cvi_scores.csv

# 4. Statistical comparisons and figures (R)
Rscript scripts/R/statistical_comparisons.R
Rscript scripts/R/phenotypic_atlas_figures.R
```
