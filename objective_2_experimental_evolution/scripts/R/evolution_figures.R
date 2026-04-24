library(tidyverse)
library(ggpubr)
library(patchwork)

REGIME_COLORS <- c(
  "thermal"   = "#D62728",
  "osmotic"   = "#1F77B4",
  "control"   = "#7F7F7F"
)

cai <- read_csv("results/tables/cai_scores.csv")
traj <- read_csv("results/tables/trajectory_summary.csv")

# Figure 2A: CAI trajectories over generations (mean ± SE per regime × species)
fig_traj <- cai %>%
  group_by(species, regime, generation) %>%
  summarise(mean_CAI = mean(CAI), se_CAI = sd(CAI) / sqrt(n()), .groups = "drop") %>%
  ggplot(aes(x = generation, y = mean_CAI, color = regime, fill = regime)) +
  geom_ribbon(aes(ymin = mean_CAI - se_CAI, ymax = mean_CAI + se_CAI), alpha = 0.2, color = NA) +
  geom_line(size = 0.8) +
  geom_point(size = 1.5) +
  facet_wrap(~species, nrow = 1) +
  scale_color_manual(values = REGIME_COLORS) +
  scale_fill_manual(values = REGIME_COLORS) +
  labs(
    x = "Generation", y = "Composite Adaptation Index (CAI)",
    title = "A. Phenotypic adaptation trajectories across 1,000 generations",
    color = "Regime", fill = "Regime"
  ) +
  theme_pubr() +
  theme(strip.text = element_text(face = "italic"))

# Figure 2B: Final CAI at generation 1000 by species
fig_final <- cai %>%
  filter(generation == 1000) %>%
  ggplot(aes(x = reorder(species, CAI, median), y = CAI, fill = regime)) +
  geom_boxplot(position = position_dodge(0.8), width = 0.6, outlier.shape = 21) +
  scale_fill_manual(values = REGIME_COLORS) +
  labs(
    x = NULL, y = "CAI at generation 1,000",
    title = "B. Cumulative adaptation at endpoint",
    fill = "Regime"
  ) +
  theme_pubr() +
  theme(axis.text.x = element_text(face = "italic"))

fig_combined <- fig_traj / fig_final + plot_layout(heights = c(2, 1))
ggsave("figures/Figure2_evolution_trajectories.pdf", fig_combined,
       width = 14, height = 10, dpi = 300)
ggsave("figures/Figure2_evolution_trajectories.png", fig_combined,
       width = 14, height = 10, dpi = 300)

cat("Figures saved to figures/\n")
