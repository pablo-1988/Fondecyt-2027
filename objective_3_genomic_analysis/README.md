# Objective 3: Whole-Genome Sequencing Analysis — Illumina + Oxford Nanopore

## Goal

Generate a comprehensive map of genomic convergence during experimental evolution, using:
- **Illumina short-read WGS** → SNPs, small indels, allele frequency trajectories
- **Oxford Nanopore long-read sequencing** → Structural variants (SVs), CNVs, aneuploidies

## Sequencing Design

| Platform | Samples | Coverage | Purpose |
|----------|---------|----------|---------|
| Illumina (2×150 bp) | All 40 lines × 6 checkpoints (pop-level) | ≥50× | SNP/indel temporal trajectories |
| ONT MinION (R10.4) | Top 3 colonies per line × gen 0, 500, 1000 | ≥50× | Structural variants, aneuploidies |

## Pipeline Overview

```
Raw reads (FASTQ)
    │
    ├── Illumina → FastQC → Trimmomatic → BWA-MEM → GATK HaplotypeCaller → VQSR
    │                                                      ↓
    │                                           Allele frequency trajectories
    │
    └── ONT     → Dorado (basecalling) → minimap2 → Sniffles2
                                                      ↓
                                           Structural variant calls
```

## Running the Pipeline

```bash
# Activate conda environment
conda activate candida-genomics

# Run full Snakemake pipeline (dry run first)
cd pipelines/snakemake/
snakemake -n --configfile config.yaml

# Full run (adjust --cores to your system)
snakemake --cores 16 --configfile config.yaml

# ONT structural variant calling (separate script)
bash scripts/bash/nanopore_sv_calling.sh data/raw/ont/ data/processed/sv/
```

## Key Outputs

| Output | Location | Script |
|--------|----------|--------|
| SNP/indel VCF files | `results/variants/` | Snakemake pipeline |
| Allele frequency trajectories | `results/variants/af_trajectories.csv` | `scripts/python/allele_frequency_trajectories.py` |
| Convergent evolution table | `results/variants/convergent_genes.csv` | `scripts/python/convergent_evolution_analysis.py` |
| Structural variant calls | `results/structural_variants/` | `scripts/bash/nanopore_sv_calling.sh` |
