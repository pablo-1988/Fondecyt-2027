library(tidyverse)
library(ggpubr)
library(patchwork)
library(RColorBrewer)

SPECIES_COLORS <- c(
  "C_parapsilosis"  = "#E41A1C",
  "C_sake"          = "#377EB8",
  "C_railenensis"   = "#4DAF4A",
  "C_boleticola"    = "#FF7F00"
)

cvi <- read_csv("results/tables/cvi_scores.csv")
tpc <- read_csv("results/tables/tpc_parameters.csv")

# Figure 1A: CVI boxplot by species
fig_cvi <- ggplot(cvi, aes(x = reorder(species, CVI, median), y = CVI, fill = species)) +
  geom_boxplot(outlier.shape = 21, width = 0.5) +
  geom_jitter(width = 0.1, size = 1.5, alpha = 0.6) +
  scale_fill_manual(values = SPECIES_COLORS) +
  labs(
    x = NULL, y = "Composite Virulence Index (CVI)",
    title = "A. Virulence potential of ancestral isolates"
  ) +
  theme_pubr() +
  theme(legend.position = "none")

# Figure 1B: T_opt boxplot by species
fig_topt <- ggplot(tpc, aes(x = reorder(species, T_opt, median), y = T_opt, fill = species)) +
  geom_boxplot(outlier.shape = 21, width = 0.5) +
  geom_jitter(width = 0.1, size = 1.5, alpha = 0.6) +
  geom_hline(yintercept = 37, linetype = "dashed", color = "red", alpha = 0.7) +
  annotate("text", x = 0.6, y = 37.5, label = "37°C (mammalian)", size = 3, color = "red") +
  scale_fill_manual(values = SPECIES_COLORS) +
  labs(
    x = NULL, y = "Optimal growth temperature T_opt (°C)",
    title = "B. Thermal optimum of ancestral isolates"
  ) +
  theme_pubr() +
  theme(legend.position = "none")

# Figure 1C: Thermal breadth vs r_max scatter
fig_scatter <- ggplot(tpc, aes(x = thermal_breadth, y = r_max, color = species, shape = species)) +
  geom_point(size = 3, alpha = 0.8) +
  scale_color_manual(values = SPECIES_COLORS) +
  labs(
    x = "Thermal breadth (°C)",
    y = "Maximum growth rate r_max (OD/h)",
    title = "C. Thermal breadth vs. growth capacity",
    color = "Species", shape = "Species"
  ) +
  theme_pubr()

# Combine and save
fig_combined <- fig_cvi | fig_topt | fig_scatter
ggsave("figures/Figure1_phenotypic_baseline.pdf", fig_combined,
       width = 14, height = 5, dpi = 300)
ggsave("figures/Figure1_phenotypic_baseline.png", fig_combined,
       width = 14, height = 5, dpi = 300)

cat("Figures saved to figures/\n")
