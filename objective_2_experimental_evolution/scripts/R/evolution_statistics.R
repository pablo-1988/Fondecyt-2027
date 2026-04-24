library(tidyverse)
library(lme4)
library(emmeans)
library(rstatix)

cai <- read_csv("results/tables/cai_scores.csv")

# Linear mixed-effects model: CAI ~ generation * regime + (1|line_id)
model_cai <- lmer(CAI ~ generation * regime + species + (1 | line_id), data = cai)
summary(model_cai)

# Post-hoc: pairwise comparison between regimes at generation 1000
emm <- emmeans(model_cai, ~ regime | generation,
               at = list(generation = c(0, 200, 400, 600, 800, 1000)))
pairs_result <- pairs(emm, adjust = "bonferroni")

sink("results/statistics/lmer_CAI_summary.txt")
summary(model_cai)
cat("\n\nPost-hoc pairwise comparisons:\n")
print(pairs_result)
sink()

# Kruskal-Wallis: CAI at generation 1000 by species × regime
gen1000 <- filter(cai, generation == 1000)
kw_final <- gen1000 %>%
  group_by(regime) %>%
  kruskal_test(CAI ~ species)

write_csv(kw_final, "results/statistics/kruskal_CAI_gen1000.csv")
cat("Statistics saved.\n")
