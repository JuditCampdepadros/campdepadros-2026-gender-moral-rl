# =============================================================
# GLMM of harm-based conflictual choices  —  Supplementary Note 7
#   Produces:  Table S7 (model comparison)  -> glmm_choices_model_comparison.csv
#              Table S8 (frequentist GLMM)  -> glmm_choices_frequentist_*.csv
#              Table S9 (Bayesian GLMM)     -> glmm_choices_bayesian_full_table.csv
#                                              (the last one is read by figure_3.R)
#
# This script FITS the models (slow: the Bayesian brm fit). Figure 3 reads the
# saved Bayesian table and only plots — keep the split so plotting never refits.
# Run in server for quicker performance
# =============================================================

library(dplyr)
library(tidyr)
library(glmmTMB)
library(lme4)
library(broom.mixed)
library(emmeans)
library(performance)
library(DHARMa)
library(brms)
library(marginaleffects)
source(here::here("config.R"))

cores <- parallel::detectCores()

# ---- Data source --------------------------------------------------
source(here::here("config.R"))
data <- read.csv(data_file("both_datasets"))
# Expected cols: sub, block, trial, response (0/1), target (WT/MT/ST),
#                gender (Woman/Man), experiment (1 = between, 2 = within)

data$trial_z    <- as.numeric(scale(data$trial, center = TRUE, scale = TRUE)) # z-score trial
data$sub        <- factor(data$sub)
data$gender     <- factor(data$gender)
data$target     <- factor(data$target)
data$experiment <- factor(data$experiment)

# =============================================================
# 1. Frequentist model comparison  (Table S7)
# =============================================================
m1  <- glmmTMB(response ~ gender * target * experiment + (1 | sub),
               family = binomial, data = data)
m2  <- glmmTMB(response ~ gender * target * experiment * trial_z + (1 | sub),
               family = binomial, data = data)
m3  <- glmmTMB(response ~ gender * target * experiment + (1 + target | sub),
               family = binomial, data = data)
m4  <- glmmTMB(response ~ gender * target * experiment * trial_z + (1 + trial_z | sub),
               family = binomial, data = data)
m5  <- glmmTMB(response ~ gender * target * experiment * trial_z + (1 + target | sub),
               family = binomial, data = data)
m6  <- glmmTMB(response ~ gender * target * experiment * trial_z + (1 + trial_z + target | sub),
               family = binomial, data = data)   # <- winning model
m7  <- glmmTMB(response ~ gender * target * experiment * trial_z + block + (1 + target | sub),
               family = binomial, data = data)
m8  <- glmmTMB(response ~ gender * target * experiment * trial_z + block + (1 + trial_z | sub),
               family = binomial, data = data)
m9  <- glmmTMB(response ~ gender * target * experiment * trial_z + block + (1 + trial_z + target | sub),
               family = binomial, data = data)
m10 <- glmmTMB(response ~ gender * target * experiment * trial_z * block + (1 + target | sub),
               family = binomial, data = data)
m11 <- glmmTMB(response ~ gender * target * experiment * trial_z * block + (1 + trial_z | sub),
               family = binomial, data = data)
m12 <- glmmTMB(response ~ gender * target * experiment * trial_z * block + (1 + trial_z + target | sub),
               family = binomial, data = data)

models <- list(m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12)

# Nested-model likelihood ratio tests + delta AIC/BIC
anova_res <- anova(m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, test = "Chisq")
model_comparison <- as.data.frame(anova_res) %>%
  mutate(p.value  = ifelse(`Pr(>Chisq)` < 0.001, "<0.001", round(`Pr(>Chisq)`, 3)),
         deltaAIC = AIC - min(AIC, na.rm = TRUE),
         deltaBIC = BIC - min(BIC, na.rm = TRUE)) %>%
  select(Df, AIC, BIC, logLik, deviance, Chisq, `Chi Df`, p.value, deltaAIC, deltaBIC)

write.csv(model_comparison, tab_path("glmm_choices_model_comparison.csv"), row.names = TRUE)

# Convergence check per model (inspect interactively; not written out)
invisible(lapply(models, function(m) {
  list(VarCorr(m), diagnose(m), max_gradient = max(abs(m$fit$par)))
}))

# =============================================================
# 2. GLMM appropriateness checks (DHARMa) — diagnostic, screen only
# =============================================================
sim_res <- simulateResiduals(fittedModel = m6, n = 1000)
plot(sim_res); testDispersion(sim_res)
plotResiduals(sim_res, form = data$trial_z)

# =============================================================
# 3. Winning model m6 — frequentist tables  (Table S8)
# =============================================================
fixed_df <- broom.mixed::tidy(m6, effects = "fixed") %>%
  mutate(lower = estimate - 1.96 * std.error,
         upper = estimate + 1.96 * std.error,
         t     = estimate / std.error,
         p     = ifelse(p.value < 0.001, "<0.001", as.character(round(p.value, 3))),
         `95% CI` = paste0(round(lower, 2), " - ", round(upper, 2))) %>%
  select(term, Est_Beta = estimate, SE = std.error, `95% CI`, t_value = t, p)

vc <- VarCorr(m6)$cond$sub
rand_df <- data.frame(Group = "sub", Name = rownames(vc),
                      Variance = diag(vc), S.D. = sqrt(diag(vc)))
r2_vals <- as.matrix(r2_nakagawa(m6))

write.csv(fixed_df, tab_path("glmm_choices_frequentist_fixed_effects.csv"),  row.names = FALSE)
write.csv(rand_df, tab_path("glmm_choices_frequentist_random_effects.csv"), row.names = FALSE)
write.csv(r2_vals, tab_path("glmm_choices_frequentist_r2.csv"),             row.names = FALSE)

# ---- Estimated marginal means / contrasts (reported in text) ------
emm_contrast <- pairs(emmeans(m6, ~ gender, type = "response"),
                      reverse = TRUE, infer = TRUE)
emm_df <- as.data.frame(emm_contrast)
emm_out <- data.frame(Contrast = as.character(emm_df$contrast),
                      Odds_ratio = round(emm_df$odds.ratio, 3),
                      SE = round(emm_df$SE, 3),
                      CrI_low = round(emm_df$asymp.LCL, 3),
                      CrI_high = round(emm_df$asymp.UCL, 3),
                      z = round(emm_df$z.ratio, 3),
                      p = signif(emm_df$p.value, 3))
readr::write_excel_csv(emm_out, tab_path("glmm_choices_gender_marginal_or.csv"))

# Additional contrasts (printed for the text; not written out)
emmeans(m6, ~ gender | experiment + target)
emmeans(m6, pairwise ~ target, adjust = "none", type = "response")
contrast(emtrends(m6, ~ gender | experiment, var = "trial_z"), method = "pairwise")
contrast(emtrends(m6, ~ target | experiment, var = "trial_z"), method = "pairwise")

# =============================================================
# 4. Bayesian GLMM  (Table S9)
# =============================================================
bayes_model <- brm(
  response ~ gender * target * experiment * trial_z + (1 + trial_z + target | sub),
  data = data, family = bernoulli(link = "logit"),
  backend = "cmdstanr", chains = 4, iter = 2000, warmup = 1000, cores = cores
)
saveRDS(bayes_model, results_path("glmm_choices_bayesian_model.rds"))

# Reported posterior contrasts (printed for the text)
emmeans(bayes_model, ~ gender, type = "response") |> pairs(reverse = TRUE)
emmeans(bayes_model, ~ target, type = "response") |> pairs(reverse = TRUE)
avg_comparisons(bayes_model, variables = list(gender = "pairwise"),
                comparison = "lnoravg", transform = exp)

# ---- Results table: OR + 95% CrI (human-readable) -----------------
fixed_effects <- as.data.frame(summary(bayes_model)$fixed)
fixed_effects$Parameter <- rownames(fixed_effects)
rownames(fixed_effects) <- NULL
fixed_effects <- fixed_effects %>%
  mutate(OR = exp(Estimate), OR_lower = exp(`l-95% CI`), OR_upper = exp(`u-95% CI`))

results_table <- fixed_effects %>%
  mutate(`95% CrI` = paste0(round(OR_lower, 2), " - ", round(OR_upper, 2))) %>%
  select(Parameter, OR, `95% CrI`)
write.csv(results_table, tab_path("glmm_choices_bayesian_results.csv"), row.names = FALSE)

# ---- Full supplementary table (Table S9) — READ BY figure_3.R -----
# Plain CSV (numeric columns), so figure_3.R needs no locale parsing.
supp_table <- fixed_effects %>%
  select(Parameter, Estimate, Est.Error, `l-95% CI`, `u-95% CI`,
         OR, OR_lower, OR_upper, Rhat, Bulk_ESS, Tail_ESS)
write.csv(supp_table, data_file("glmm_bayesian_full"), row.names = FALSE)