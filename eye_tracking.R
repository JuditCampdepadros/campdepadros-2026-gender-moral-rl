# =============================================================================
# eye_tracking.R  —  Supplementary Note 16
#   Visual attention to the shock outcome, and choice replication in the
#   eye-tracking subsample.
#
# Produces:
#   Figure S4            -> outputs/figures/eye_shock_outcome.pdf
#   Table S33 (choice)   -> outputs/tables/glmm_choices_bayesian_eye_subset.csv
#   Table S34 (trial)    -> outputs/tables/glmm_eye_shock_trial.csv
#   Table S35 (average)  -> outputs/tables/glmm_eye_shock_avg.csv
#
# Starts from the pre-processed, eye-tracking subset (data/subset_eye_tracking.csv)
# =============================================================================

library(dplyr)
library(ggplot2)
library(ggbeeswarm)
library(patchwork)
library(brms)
library(BayesFactor)
source(here::here("config.R"))

set.seed(123)
BRM <- list(chains = 4, cores = 4, iter = 4000, warmup = 1000,
            control = list(adapt_delta = 0.95), seed = 123, refresh = 0)

# ---- 1. Data ---------------------------------------------------------------
eye <- read.csv(file.path(DATA_DIR, "subset_eye_tracking.csv"))

# accept either column name for the trial-level harm-reducing choice
if ("percentage_harm_reducing" %in% names(eye))
  eye <- rename(eye, harm_reducing_choice = percentage_harm_reducing)

# reference levels to match the Supplement tables:
#   target: MT (reference) -> targetST, targetWT
#   gender: Man (reference) -> genderWoman
#   experiment: 1 (reference) -> experiment2
eye <- eye %>%
  mutate(
    target      = factor(target, levels = c("MT", "WT", "ST")),
    gender      = factor(gender, levels = c("Man", "Woman")),
    experiment  = factor(experiment),
    sub         = factor(sub)
  ) %>%
  group_by(experiment) %>%
  mutate(trial_z = as.numeric(scale(trial))) %>%     # standardized within experiment
  ungroup()

fixed_df <- function(fit) {                          # tidy brms fixed-effects table
  data.frame(Parameter = rownames(summary(fit)$fixed), summary(fit)$fixed, row.names = NULL)
}

# ---- 2. Figure S4 : % looking at shock, by target (A) and gender (B) -------
target_cols <- c("MT" = "#87C2D6", "WT" = "#FFB6C1", "ST" = "#FFFFFF")

sub_by_target <- eye %>% group_by(sub, target) %>%
  summarise(mean_shock = mean(percent_looking_shock, na.rm = TRUE), .groups = "drop")
sub_by_gender <- eye %>% group_by(sub, gender) %>%
  summarise(mean_shock = mean(percent_looking_shock, na.rm = TRUE), .groups = "drop")

pA <- ggplot(sub_by_target, aes(target, mean_shock, fill = target)) +
  geom_bar(stat = "summary", fun = "mean", color = "black") +
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2) +
  geom_quasirandom(alpha = 0.5, size = 1.5, width = 0.15) +
  scale_fill_manual(values = target_cols) +
  labs(x = "Target", y = "% time looking at shock outcome") +
  theme_minimal() +
  theme(legend.position = "none", axis.title = element_text(size = 20), axis.text = element_text(size = 18))

pB <- ggplot(sub_by_gender, aes(gender, mean_shock, fill = gender)) +
  geom_bar(stat = "summary", fun = "mean", color = "black") +
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2) +
  geom_quasirandom(alpha = 0.5, size = 1.5, width = 0.15) +
  scale_fill_manual(values = COLOR_GENDER) +
  labs(x = "Decision-maker gender", y = "% time looking at shock outcome") +
  theme_minimal() +
  theme(legend.position = "none", axis.title = element_text(size = 20), axis.text = element_text(size = 18))

ggsave(fig_path("eye_shock_outcome.pdf"), (pA | pB) + plot_annotation(tag_levels = "A"),
       width = 10, height = 8)

# ---- 3. Table S34 : trial-level attention to the shock outcome -------------
m_trial <- do.call(brm, c(list(
  formula = percent_looking_shock ~ harm_reducing_choice * gender * target +
    experiment + block + trial + (1 | sub),
  data = eye, family = gaussian()), BRM))
write.csv(fixed_df(m_trial), tab_path("glmm_eye_shock_trial.csv"), row.names = FALSE)

# ---- 4. Table S35 : average (per-participant-per-target) attention ---------
# harm_reducing_percentage = each participant's % harm-reducing choices.
#   hr <- read.csv(file.path(DATA_DIR, "<prosocial_percentage>.csv"))  # sub, harm_reducing_percentage
hr <- eye %>% group_by(sub) %>%
  summarise(harm_reducing_percentage = mean(harm_reducing_choice, na.rm = TRUE) * 100, .groups = "drop")

avg <- eye %>%
  group_by(sub, target, gender, experiment) %>%
  summarise(avg_percent_shock = mean(percent_looking_shock, na.rm = TRUE), .groups = "drop") %>%
  left_join(hr, by = "sub")

m_avg <- do.call(brm, c(list(
  formula = avg_percent_shock ~ harm_reducing_percentage * gender * target +
    experiment + (1 | sub),
  data = avg, family = gaussian()), BRM))
write.csv(fixed_df(m_avg), tab_path("glmm_eye_shock_avg.csv"), row.names = FALSE)

# ---- 5. Table S33 : choice replication in the eye-tracking subsample -------
# Experiment 1 eye participants completed only MT, so target and experiment are
# confounded -> fit separate models per experiment (gender x trial for Exp 1;
# gender x target x trial for Exp 2). Random slope for target only in Exp 2.
d1 <- droplevels(filter(eye, experiment == "1"))
d2 <- droplevels(filter(eye, experiment == "2"))

m_choice1 <- do.call(brm, c(list(
  formula = harm_reducing_choice ~ gender * trial_z + (1 + trial_z | sub),
  data = d1, family = bernoulli()), BRM))
m_choice2 <- do.call(brm, c(list(
  formula = harm_reducing_choice ~ gender * target * trial_z + (1 + trial_z + target | sub),
  data = d2, family = bernoulli()), BRM))

tab_S33 <- bind_rows(
  cbind(Experiment = "Experiment 1", fixed_df(m_choice1)),
  cbind(Experiment = "Experiment 2", fixed_df(m_choice2)))
write.csv(tab_S33, tab_path("glmm_choices_bayesian_eye_subset.csv"), row.names = FALSE)

# ---- 6. Aggregate check reported in the text -------------------------------
# Per-participant harm-reducing proportion, Woman vs Man (Wilcoxon + Bayesian t-test)
agg <- eye %>% group_by(sub, gender) %>%
  summarise(p_harm = mean(harm_reducing_choice, na.rm = TRUE), .groups = "drop")
print(wilcox.test(p_harm ~ gender, data = agg))
print(ttestBF(formula = p_harm ~ gender, data = as.data.frame(agg)))
