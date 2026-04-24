# Objective 2: Experimental Evolution Under Thermal and Osmotic Stress

## Goal

Determine whether climate-relevant stressors (progressive thermal increase and osmotic stress) can drive ancestral Patagonian *Candida* isolates toward pathogenic phenotypes across 1,000 generations.

## Experimental Design

| Factor | Levels |
|--------|--------|
| Species | *C. sake*, *C. railenensis*, *C. boleticola*, *C. parapsilosis* |
| Selective regime | Thermal evolution (20→42°C), Osmotic evolution (0→2M NaCl), Permissive control |
| Biological replicates | 5 per regime |
| **Total lines** | **4 × 2 × 5 = 40 evolution lines** |
| Checkpoints | Generations 0, 200, 400, 600, 800, 1,000 |

## Key Outputs

| Output | Description | Script |
|--------|-------------|--------|
| Composite Adaptation Index (CAI) | Mean z-score of Δ(evolved − ancestral) across traits | `scripts/python/cai_composite_adaptation_index.py` |
| Evolution trajectories | Longitudinal phenotypic change per line/checkpoint | `scripts/python/evolution_trajectory_analysis.py` |
| Statistical models | Mixed-effects models for adaptation over time | `scripts/R/evolution_statistics.R` |
| Evolution figures | Time-series plots, heatmaps per line | `scripts/R/evolution_figures.R` |

## Running the Analysis

```bash
# Calculate CAI per checkpoint
python scripts/python/cai_composite_adaptation_index.py \
    --ancestral ../objective_1_phenotypic_baseline/results/tables/cvi_scores.csv \
    --evolved data/processed/evolved_phenotypes.csv \
    --output results/tables/cai_scores.csv

# Trajectory analysis
python scripts/python/evolution_trajectory_analysis.py \
    --input results/tables/cai_scores.csv \
    --output results/tables/trajectory_summary.csv

# Statistics and figures (R)
Rscript scripts/R/evolution_statistics.R
Rscript scripts/R/evolution_figures.R
```
