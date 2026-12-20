# =============================================================
# Figure 3 — Posterior odds ratios predicting harm-reducing choices
#   Forest plot of the Bayesian GLMM odds ratios (95% CrI),
#   direction-coded by significance.
#
# Reads the Bayesian GLMM results table produced by
#   glmm_choices_model_fits.R  (Supplementary Note 7, Table S9).
# This script does NOT fit any model — it only plots saved results.
# =============================================================

library(dplyr)
library(ggplot2)
library(stringr)
source(here::here("config.R"))

# ---- Load saved Bayesian results ----------------------------------
effects <- read.csv(data_file("glmm_bayesian_full"))             # plain comma CSV
str(effects)      # OR, OR_lower, OR_upper etc. should say "num", not "chr"

# Preserve the table's parameter order (top row plotted at top).
effects$Parameter <- factor(effects$Parameter, levels = rev(unique(effects$Parameter)))

# Direction-coded significance from the OR credible interval.
effects <- effects %>%
  mutate(sig = case_when(
    OR_lower > 1 ~ "Sig. OR > 1",
    OR_upper < 1 ~ "Sig. OR < 1",
    TRUE         ~ "Inconclusive"
  ))

## ---- Source data for Figure 3 (exact values plotted) ----------------------
write.csv(effects, src_path("figure_3_source_data.csv"), row.names = FALSE)

# ---- Forest plot --------------------------------------------------
p_or <- ggplot(effects, aes(x = Parameter, y = OR, color = sig)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey40") +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = OR_lower, ymax = OR_upper), width = 0.15) +
  coord_flip(ylim = c(min(effects$OR_lower) * 0.9, max(effects$OR_upper) * 1.1)) +
  scale_color_manual(values = c(
    "Sig. OR > 1"  = "darkolivegreen3",
    "Sig. OR < 1"  = "coral3",
    "Inconclusive" = "black"
  )) +
  labs(title = "Posterior odds ratios (95% CrI) from Bayesian GLMM",
       y = "Odds Ratio (95% CrI)", x = NULL, color = "Significance") +
  theme_minimal(base_size = 13) +
  theme(panel.grid.minor = element_blank(),
        axis.text.y  = element_text(size = 14),
        axis.text.x  = element_text(size = 12),
        axis.title   = element_text(size = 24))

ggsave(fig_path("figure_3.pdf"), p_or, width = 10, height = 8, units = "in")
