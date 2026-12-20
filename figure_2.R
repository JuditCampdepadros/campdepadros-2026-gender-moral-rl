# =============================================================
# Figure 2 — Trial-wise harm-reducing choices
#   Panel A: choices over trials by gender x experiment (avg / MT / WT / ST)
#   Panel B: group preferences over trials, Experiment 1 (solid)
#   Panel C: group preferences over trials, Experiment 2 (dashed)
#
# MANUAL STEP (documented, not code):
#   Panel A stimulus photos (MT / WT / ST) are overlaid in Illustrator.
# =============================================================

library(dplyr)
library(ggplot2)
library(patchwork)
library(here)

# ---- Data source --------------------------------------------------
source(here::here("config.R"))
data <- read.csv(data_file("both_datasets"))
# Expected cols: sub, block, trial, response (0/1), target (WT/MT/ST),
#                gender (Woman/Man), experiment (1 = between, 2 = within)

color_palette_gender <- c("Woman" = "#C25F6E", "Man" = "#5696AD")

# =============================================================
# PANEL A — choices over trials by target (avg / MT / WT / ST)
# =============================================================
exp1 <- filter(data, experiment == 1)
exp2 <- filter(data, experiment == 2)

# 'avg' facet, built per design:
#   Exp 1 (between): duplicate all rows as target = "avg"
exp1_avg <- exp1 %>% mutate(target = "avg")
#   Exp 2 (within): average across the 3 targets within subject/trial
exp2_avg <- exp2 %>%
  group_by(sub, block, trial, gender) %>%
  summarise(response = mean(response, na.rm = TRUE), .groups = "drop") %>%
  mutate(target = "avg", experiment = 2)

# Keep a common column set so bind_rows() introduces no NA columns
keep <- c("sub", "block", "trial", "gender", "response", "target", "experiment")
data_A <- bind_rows(
  exp1     %>% select(any_of(keep)),
  exp1_avg %>% select(any_of(keep)),
  exp2     %>% select(any_of(keep)),
  exp2_avg %>% select(any_of(keep))
)

# Two-step between-subject SE
# (1) collapse each subject to one value per trial (mean over their blocks); 
# (2) mean/SD across subjects, with se = SD / sqrt(n_subjects). Do NOT pool raw trials — that understates SE.
raw_summary <- data_A %>%
  group_by(sub, gender, experiment, target, trial) %>%              # step 1: per subject/trial
  summarise(resp_sub = mean(response, na.rm = TRUE), .groups = "drop") %>%
  group_by(gender, experiment, target, trial) %>%                  # step 2: across subjects
  summarise(mean_choice = mean(resp_sub, na.rm = TRUE),
            sd_choice   = sd(resp_sub, na.rm = TRUE),
            n           = n(),                                     # number of subjects
            se_choice   = sd_choice / sqrt(n),
            .groups = "drop") %>%
  mutate(target     = factor(target, levels = c("avg", "MT", "WT", "ST")),
         experiment = factor(experiment))

panel_A <- ggplot(raw_summary,
                  aes(x = trial, y = mean_choice, color = gender,
                      linetype = experiment,
                      group = interaction(gender, experiment))) +
  geom_ribbon(aes(ymin = mean_choice - se_choice,
                  ymax = mean_choice + se_choice, fill = gender),
              alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.2) +
  scale_color_manual(values = color_palette_gender) +
  scale_fill_manual(values = color_palette_gender) +
  facet_wrap(~ target, nrow = 1) +
  scale_x_continuous(breaks = 1:10) +
  coord_cartesian(ylim = c(0.35, 0.75)) +
  labs(x = "Trial number", y = "Proportion of harm-reducing choices",
       color = "Gender", fill = "Gender", linetype = "Experiment") +
  theme_minimal(base_size = 14) +
  theme(legend.position = "right", legend.box = "vertical",
        panel.grid.minor = element_blank())

# =============================================================
# PANELS B & C — group preferences over trials
# =============================================================
classify_groups <- function(df, n_trials) {
  lower_pct <- qbinom(0.025, n_trials, 0.5) / n_trials * 100
  upper_pct <- qbinom(0.975, n_trials, 0.5) / n_trials * 100
  df %>%
    group_by(sub, gender, target) %>%
    mutate(pct_considerate = mean(response, na.rm = TRUE) * 100) %>%
    ungroup() %>%
    mutate(group = case_when(
      pct_considerate > upper_pct ~ "Considerate",
      pct_considerate < lower_pct ~ "Lucrative",
      TRUE                        ~ "Ambiguous"),
      group = factor(group, levels = c("Considerate", "Ambiguous", "Lucrative")))
}

# Two-step between-subject SE (same convention as panel A)
summarise_learning <- function(df) {
  df %>%
    group_by(sub, gender, trial, group) %>%                        # step 1: per subject/trial
    summarise(mean_sub = mean(response, na.rm = TRUE), .groups = "drop") %>%
    group_by(gender, trial, group) %>%                             # step 2: across subjects
    summarise(mean_choice = mean(mean_sub, na.rm = TRUE),
              sd_choice   = sd(mean_sub, na.rm = TRUE),
              n           = n(),
              se_choice   = sd_choice / sqrt(n),
              .groups = "drop") %>%
    mutate(group_gender = interaction(group, gender))
}

n_trials_exp1 <- length(unique(exp1$block)) * 10
n_trials_exp2 <- length(unique(exp2$block)) * 10

learning_exp1 <- summarise_learning(classify_groups(exp1, n_trials_exp1))
learning_exp2 <- summarise_learning(classify_groups(exp2, n_trials_exp2))

learning_panel <- function(df, title, linetype = "solid",
                           right_labels = FALSE, legend = TRUE) {
  p <- ggplot(df, aes(x = trial, y = mean_choice,
                      group = group_gender, color = gender, fill = gender)) +
    geom_ribbon(aes(ymin = mean_choice - se_choice, ymax = mean_choice + se_choice),
                alpha = 0.2, color = NA) +
    geom_line(linewidth = 1, linetype = linetype) +
    scale_color_manual(values = color_palette_gender) +
    scale_fill_manual(values = color_palette_gender) +
    coord_cartesian(ylim = c(0, 1), clip = "off") +
    labs(title = title, x = "Trial number",
         y = "Prop. harm-reducing choices", color = "Gender", fill = "Gender") +
    theme_minimal(base_size = 13) +
    theme(panel.grid.minor = element_blank())
  
  if (!legend) p <- p + guides(color = "none", fill = "none")
  
  if (right_labels) {                       # category labels at right edge (was Illustrator)
    label_pos <- df %>%
      group_by(group) %>%
      summarise(trial = max(trial),
                y = mean(mean_choice[trial == max(trial)]), .groups = "drop")
    p <- p +
      geom_text(data = label_pos, aes(x = trial + 0.3, y = y, label = group),
                inherit.aes = FALSE, hjust = 0, size = 4) +
      theme(plot.margin = margin(5.5, 70, 5.5, 5.5))
  }
  p
}

panel_B <- learning_panel(learning_exp1, "Group preferences over trials \u2014 Exp 1",
                          linetype = "solid",  right_labels = FALSE, legend = FALSE)
panel_C <- learning_panel(learning_exp2, "Group preferences over trials \u2014 Exp 2",
                          linetype = "dashed", right_labels = TRUE,  legend = FALSE)

# =============================================================
# ASSEMBLE  A / (B | C)  and save
# =============================================================
figure_2 <- panel_A / (panel_B | panel_C) +
  plot_layout(heights = c(1.4, 1)) +
  plot_annotation(tag_levels = "A")

ggsave(fig_path("figure_2.pdf"), figure_2, width = 12, height = 10, units = "in")


# =============================================================
# WRITE FIGURE SOURCE DATA (plotted values behind each panel)
# =============================================================
src_dir <- here::here("outputs", "source_data")
if (!dir.exists(src_dir)) dir.create(src_dir, recursive = TRUE)

write.csv(raw_summary, src_path("figure_2A_source_data.csv"), row.names = FALSE)
write.csv(learning_exp1, src_path("figure_2B_source_data.csv"), row.names = FALSE)
write.csv(learning_exp2, src_path( "figure_2C_source_data.csv"), row.names = FALSE)
