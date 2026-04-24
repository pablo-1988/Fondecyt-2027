library(tidyverse)
library(rstatix)
library(emmeans)
library(multcomp)

cvi <- read_csv("results/tables/cvi_scores.csv")
tpc <- read_csv("results/tables/tpc_parameters.csv")

# CVI: Kruskal-Wallis + Dunn post-hoc (non-parametric, n=6 per species)
kw_cvi <- cvi %>%
  kruskal_test(CVI ~ species)

dunn_cvi <- cvi %>%
  dunn_test(CVI ~ species, p.adjust.method = "bonferroni")

write_csv(kw_cvi, "results/statistics/kruskal_CVI.csv")
write_csv(dunn_cvi, "results/statistics/dunn_CVI_posthoc.csv")

# TPC parameters: Kruskal-Wallis per parameter
tpc_params <- c("T_opt", "r_max", "T_min", "T_max", "thermal_breadth")

tpc_kw <- map_dfr(tpc_params, function(param) {
  tpc %>%
    kruskal_test(formula = as.formula(paste(param, "~ species"))) %>%
    mutate(parameter = param)
})

write_csv(tpc_kw, "results/statistics/kruskal_TPC_parameters.csv")

cat("Statistical comparisons complete.\n")
cat("Kruskal-Wallis CVI: p =", kw_cvi$p, "\n")
