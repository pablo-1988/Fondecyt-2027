library(tidyverse)
library(pheatmap)
library(RColorBrewer)
library(ggpubr)
library(patchwork)

convergent <- read_csv("results/variants/convergent_genes.csv")
af_data <- read_csv("results/variants/af_trajectories_combined.csv")

# Figure 3A: Heatmap of top convergent genes × evolution lines
top_genes <- head(convergent, 30)
af_matrix <- af_data %>%
  filter(gene_id %in% top_genes$gene_id) %>%
  group_by(gene_id, line_id) %>%
  summarise(max_delta_AF = max(delta_AF_total, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = line_id, values_from = max_delta_AF, values_fill = 0)

mat <- as.matrix(af_matrix[, -1])
rownames(mat) <- af_matrix$gene_id

pheatmap(
  mat,
  color = colorRampPalette(c("white", "#2166AC", "#D62728"))(50),
  cluster_rows = TRUE, cluster_cols = TRUE,
  show_colnames = FALSE,
  main = "Max allele frequency change per gene × evolution line",
  filename = "figures/Figure3A_convergent_heatmap.pdf",
  width = 12, height = 8
)

# Figure 3B: Parallelism score distribution
fig_par <- ggplot(convergent, aes(x = n_lines, fill = as.factor(n_species))) +
  geom_histogram(binwidth = 1, color = "white") +
  scale_fill_brewer(palette = "Set2") +
  labs(
    x = "Number of independent evolution lines",
    y = "Number of genes",
    fill = "Species\nsharing",
    title = "B. Distribution of convergent selection across evolution lines"
  ) +
  theme_pubr()

ggsave("figures/Figure3B_parallelism_distribution.pdf", fig_par,
       width = 8, height = 5, dpi = 300)

cat("Figures saved to figures/\n")
