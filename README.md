# Genomic Signatures of Emerging Pathogenicity in Patagonian *Candida* Species Under Climate Change Scenarios

**Fondecyt Regular 2027 — Principal Investigator: Pablo Villarreal**

## Project Overview

This repository contains all analytical scripts, bioinformatics pipelines, and notebooks supporting the project. The work investigates whether climate-relevant stressors can drive environmental Patagonian *Candida* species (*C. sake*, *C. railenensis*, *C. boleticola*, *C. parapsilosis*) toward pathogenic phenotypes through experimental evolution, whole-genome sequencing, and deep learning-based prediction.

## Repository Structure

The repository is organized by project objective:

```
.
├── envs/                              # Shared computational environments
├── objective_1_phenotypic_baseline/   # Phenotypic atlas of ancestral isolates
├── objective_2_experimental_evolution/ # 1,000-generation evolution experiment
├── objective_3_genomic_analysis/      # Illumina + Oxford Nanopore WGS analysis
├── objective_4_deep_learning/         # Pathogenicity prediction model
└── docs/                              # Methods documentation
```

## Objectives

| # | Objective | Key Output |
|---|-----------|------------|
| 1 | Phenotypic characterization of ancestral isolates | Composite Virulence Index (CVI), Thermal Performance Curves (TPC) |
| 2 | Experimental evolution under thermal/osmotic stress | 40 evolved lines, Composite Adaptation Index (CAI) |
| 3 | WGS genomic analysis (Illumina + ONT) | Variant calls, convergent evolution map, structural variants |
| 4 | Deep learning model for pathogenicity prediction | Multimodal genomic-phenomic prediction model |

## Reproducibility

### Requirements

- [Conda](https://docs.conda.io/) (recommended) or Python 3.10+
- R 4.3+
- Snakemake 7+

### Setup

```bash
# Clone repository
git clone https://github.com/[username]/candida-patagonia-genomics.git
cd candida-patagonia-genomics

# Create conda environment
conda env create -f envs/environment.yml
conda activate candida-genomics

# Install R packages
Rscript envs/R_packages.R
```

### Data Access

Raw sequencing data will be deposited in NCBI SRA upon publication. See `objective_3_genomic_analysis/data/raw/README.md` for accession numbers.

## Citation

> Villarreal P. et al. (2027). *Genomic signatures of emerging pathogenicity in Patagonian Candida species under climate change scenarios.* Fondecyt Regular Project.

## License

This project is licensed under the MIT License — see [LICENSE](LICENSE) for details.
