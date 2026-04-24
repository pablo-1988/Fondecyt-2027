# Methods Overview

## 1. Phenotypic Characterization (Objective 1)

**Thermal Performance Curves (TPC):** Growth rate measured at 12 temperatures (15–42°C) using a plate reader / Growth Profiler. Curves fitted with the Eppley (1972) unimodal model using `lmfit`. Parameters extracted: T_opt, r_max, T_min, T_max, thermal breadth.

**Composite Virulence Index (CVI):** Three virulence traits measured in vitro (n=6 independent colonies per species):
- Biofilm formation: crystal violet OD570
- Phospholipase activity: Pz ratio (colony/halo diameter on egg yolk agar)
- Protease activity: Pz ratio on BSA agar

Each trait normalized to z-score; CVI = mean of z-scores.

**Antifungal MIC:** EUCAST broth microdilution for fluconazole, amphotericin B, caspofungin, voriconazole. MIC values treated as continuous variables.

**Statistical comparisons:** Kruskal-Wallis test with Bonferroni-corrected Dunn post-hoc (n=6 per species).

## 2. Experimental Evolution (Objective 2)

**Design:** 4 species × 2 selective regimes × 5 replicates = 40 evolution lines, run for 1,000 generations.

**Thermal regime:** Progressive temperature escalation (20→42°C in 2°C steps every 100 generations).

**Osmotic regime:** Progressive NaCl increase (0→2M in 0.2M steps every 100 generations).

**Checkpoints:** Generations 0, 200, 400, 600, 800, 1,000. At each checkpoint: population-level phenotyping + 10 single-colony isolates.

**Composite Adaptation Index (CAI):** Mean of z-score normalized Δ(evolved − ancestral) across all phenotypic traits.

**Statistics:** Linear mixed-effects model (lme4): CAI ~ generation × regime + species + (1|line_id).

## 3. Genomic Analysis (Objective 3)

**Illumina WGS:** Quality control (FastQC, Trimmomatic), alignment (BWA-MEM v0.7.17), duplicate marking (Picard), variant calling (GATK HaplotypeCaller in GVCF mode), joint genotyping + VQSR filtering (SNP TS ≥ 99.0%, indel TS ≥ 95.0%).

**Oxford Nanopore:** Basecalling (Dorado v0.8 HAC mode), alignment (minimap2), structural variant calling (Sniffles2 v2.3), population-level SV merging.

**Convergent evolution:** SNPs with Δf > 0.1 per 200 generations across ≥ 2 independent lines flagged as candidates. Selection coefficients estimated via Burke et al. (2010) log-ratio method.

## 4. Deep Learning (Objective 4)

**Feature matrix:** Integrated genomic (allele frequencies of convergent genes, SV presence/absence) and phenotypic (CVI, CAI, TPC parameters) features.

**Architecture:** Multimodal neural network — separate encoders for genomic and phenotypic modalities, late fusion, binary classification head.

**Training:** 5-fold stratified cross-validation, Adam optimizer, early stopping (patience=10). Evaluation: ROC-AUC, AUPRC.
