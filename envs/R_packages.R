required_packages <- c(
  "tidyverse",    # ggplot2, dplyr, tidyr, readr
  "ggplot2",
  "dplyr",
  "tidyr",
  "readr",
  "purrr",
  "forcats",
  "stringr",
  "lubridate",

  # Statistics
  "lme4",         # Mixed-effects models
  "emmeans",      # Estimated marginal means
  "multcomp",     # Multiple comparisons
  "rstatix",      # Pipe-friendly stats
  "car",          # ANOVA type II/III

  # Visualization
  "cowplot",      # Publication-ready figures
  "ggpubr",       # ggplot2-based publication figures
  "pheatmap",     # Heatmaps
  "RColorBrewer", # Color palettes
  "viridis",      # Colorblind-friendly palettes
  "patchwork",    # Combining ggplot2 figures

  # Genomics / Bioinformatics
  "ape",          # Phylogenetics
  "phytools",     # Phylogenetic tools
  "vegan",        # Multivariate ecology

  # Reporting
  "rmarkdown",
  "knitr",
  "kableExtra"
)

install_if_missing <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}

invisible(lapply(required_packages, install_if_missing))

bioc_packages <- c("Biostrings", "GenomicRanges", "VariantAnnotation")
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
BiocManager::install(bioc_packages, ask = FALSE)

cat("All R packages installed successfully.\n")
