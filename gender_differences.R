###################################################################################
## 02 - Gender differences across ALL predictor sets  ->  Figure 5
##      (run individual_differences.R first)
###################################################################################

library(dplyr); library(tidyr); library(purrr); library(tibble)
library(ggplot2); library(patchwork); library(stringr); library(grid)
library(effectsize); library(BayesFactor); library(openxlsx); library(cowplot)

## Paths + helpers (resolved from config.R)
source(here::here("config.R"))
source(here::here("helper_functions.R"))

results_path <- RESULTS_DIR                      # outputs/results
plots_path   <- OUTPUT_FIG_DIR                   # outputs/figures
suppl_path   <- file.path(DATA_ROOT, "outputs")  # file.path(suppl_path,"tables") == outputs/tables

load(file.path(DERIVED_DIR, "prepared_dfs.RData"))   # produced by indiv_differences.R (run it first)

format_p <- function(p) {
  ifelse(is.na(p), NA,
         ifelse(p < 0.001, "< .001", formatC(round(p, 3), format = "f", digits = 3)))
}

## =================================================================
## 1. GENDER-DIFFERENCE PIPELINE
## =================================================================
run_gender_diff_pipeline <- function(
    df,
    exclude_cols = character(),   # dataset-specific non-predictors (e.g. "bias", "GVS")
    results_dir,
    suppl_dir,
    plot_dir,
    file_prefix
) {
  
  ## Binary gender only (non-binary participants cannot enter a two-group test)
  df <- df %>%
    filter(gender %in% c("Man", "Woman")) %>%
    rename(Gender = gender)
  
  always_exclude <- c("sub", "sub", "gender", "Gender",
                      "target", "percentage_WT", "percentage_ST", "percentage_MT", "percentage_harm_reducing")
  
  question_cols <- setdiff(colnames(df), c(always_exclude, exclude_cols))
  
  ## ---- Welch's t-tests / Wilcoxon -------------------------------------------------
  gender_ttest_results <- gender_ttests(df, question_cols)
  
  ## ---- Signed rank-biserial effect sizes (positive = higher in women) ------
  es_tbl <- map_dfr(question_cols, function(q) {
    d2 <- df[, c(q, "Gender")]
    names(d2)[1] <- "y"
    d2 <- d2[!is.na(d2$y), ]
    
    if (length(unique(d2$Gender)) < 2 ||
        sum(d2$Gender == "Woman") < 2 || sum(d2$Gender == "Man") < 2) {
      return(tibble(question = q, rank_biserial = NA_real_,
                    rb_lo = NA_real_, rb_hi = NA_real_))
    }
    es <- effectsize::rank_biserial(y ~ Gender, data = d2)
    tibble(question = q,
           rank_biserial = -es$r_rank_biserial,   # flip so positive = women higher
           rb_lo         = -es$CI_high,
           rb_hi         = -es$CI_low)
  })
  
  ## ---- Correlations with behaviour, per gender ----------------------------
  corr_avg <- compute_corrs_gender(df, qs_cols = question_cols,
                                   pro_cols = "percentage_harm_reducing")
  
  corr_wide <- corr_avg %>%
    dplyr::select(gender, question, corr, n) %>%
    pivot_wider(names_from = gender, values_from = c(corr, n))
  
  ## ---- Fisher z: does the predictor-behaviour association differ? ---------
  fisher_results <- corr_wide %>%
    rowwise() %>%
    mutate(fisher = list(fisher_z_test(r1 = corr_Woman, n1 = n_Woman,
                                       r2 = corr_Man,   n2 = n_Man))) %>%
    unnest(fisher) %>%
    mutate(p_adj = p.adjust(p_diff, method = "BH"))
  
  ## ---- Merge --------------------------------------------------------------
  plot_data <- gender_ttest_results %>%
    dplyr::select(variable, test_type, df, t_stat, p_adj_BH, BF10, n_woman, n_man) %>%
    rename(question = variable) %>%
    left_join(
      corr_avg %>%
        dplyr::select(question, gender, corr, p_corrected, BF10, n) %>%
        pivot_wider(names_from = gender, values_from = c(corr, p_corrected, BF10, n)),
      by = "question"
    ) %>%
    left_join(fisher_results %>% dplyr::select(question, z_diff, p_adj), by = "question") %>%
    left_join(es_tbl, by = "question")
  
  ## ---- Supplementary table -------------------------------------------------
  suppl_table <- plot_data %>%
    transmute(
      question,
      n_woman = n_Woman, n_man = n_Man,
      test_type, df, t_stat, t_p_adj_BH = p_adj_BH, t_BF10 = BF10,
      rank_biserial, rb_lo, rb_hi,
      woman_rho = corr_Woman, woman_p_adj_BH = p_corrected_Woman, woman_BF10 = BF10_Woman,
      man_rho   = corr_Man,   man_p_adj_BH   = p_corrected_Man,   man_BF10   = BF10_Man,
      fisher_z  = z_diff,     fisher_p_adj_BH = p_adj
    )
  
  write.csv(suppl_table,
            file.path(suppl_dir, "tables", paste0(file_prefix, "_gender_diffs.csv")),
            row.names = FALSE)
  
  ## ---- Formatted (manuscript-ready) version --------------------------------
  suppl_table_pretty <- suppl_table %>%
    transmute(
      question, n_woman, n_man,
      test_stat = case_when(
        test_type == "t-test"   ~ paste0("t(", round(df, 2), ") = ", round(t_stat, 2),
                                         ", p_BH = ", format_p(t_p_adj_BH),
                                         ", BF10 = ", signif(t_BF10, 3)),
        test_type == "Wilcoxon" ~ paste0("W = ", round(t_stat, 0),
                                         ", p_BH = ", format_p(t_p_adj_BH),
                                         ", BF10 = ", signif(t_BF10, 3))
      ),
      effect_size = paste0("r = ", round(rank_biserial, 2),
                           " [", round(rb_lo, 2), ", ", round(rb_hi, 2), "]"),
      woman_corr  = paste0("rho = ", round(woman_rho, 2),
                           ", p_BH = ", format_p(woman_p_adj_BH),
                           ", BF10 = ", signif(woman_BF10, 3)),
      man_corr    = paste0("rho = ", round(man_rho, 2),
                           ", p_BH = ", format_p(man_p_adj_BH),
                           ", BF10 = ", signif(man_BF10, 3)),
      fisher_test = paste0("z = ", round(fisher_z, 2),
                           ", p_BH = ", format_p(fisher_p_adj_BH))
    )
  
  write.xlsx(suppl_table_pretty,
             file.path(suppl_dir, "tables",
                       paste0(file_prefix, "_gender_diffs_formatted.xlsx")),
             rowNames = FALSE)
  
  list(ttests              = gender_ttest_results,
       correlations_long   = corr_avg,
       fisher_tests        = fisher_results,
       plot_data           = plot_data,
       supplementary_table = suppl_table)
}

## =================================================================
## 2. RUN FOR EVERY PREDICTOR SET
## =================================================================
gender_specs <- list(
  list(key = "Exp1_task_experience",   exp = "Experiment 1", set = "Task experience",
       df = questions_Exp1,      exclude = character()),
  list(key = "Exp1_recall",      exp = "Experiment 1", set = "Explicit recall",
       df = recall_Exp1,         exclude = "bias"),
  
  list(key = "Exp2_task_experience",   exp = "Experiment 2", set = "Task experience",
       df = questions_Exp2,      exclude = character()),
  list(key = "Exp2_recall",      exp = "Experiment 2", set = "Explicit recall",
       df = recall_Exp2,         exclude = character()),
  list(key = "Exp2_outcome_sensitivity", exp = "Experiment 2", set = "Outcome sensitivity",
       df = sensitivity_Exp2,    exclude = character()),
  list(key = "Exp2_affective_evaluation",    exp = "Experiment 2", set = "Affective evaluation",
       df = feelings_Exp2,       exclude = character()),
  ## GVS is retained here as a gender-difference measure, but is NOT a
  ## regression predictor (it is a mathematical composite of masculinity
  ## and femininity, so it is excluded from the models in indiv_differences script).
  list(key = "Exp2_trait",      exp = "Experiment 2", set = "Traits",
       df = questionnaires_Exp2, exclude = "sex_answer")
)

gender_results <- set_names(
  map(gender_specs, ~ run_gender_diff_pipeline(
    df           = .x$df,
    exclude_cols = .x$exclude,
    results_dir  = results_path,
    suppl_dir    = suppl_path,
    plot_dir     = plots_path,
    file_prefix  = .x$key
  )),
  map_chr(gender_specs, "key")
)

## =================================================================
## 3. FIGURE 5 - gender differences in level vs in prediction,
##              across all predictor sets, both experiments
## =================================================================

## ---- Pool all predictor sets into one long df ----------------------------
all_gender <- map_dfr(gender_specs, function(sp) {
  gender_results[[sp$key]]$supplementary_table %>%
    mutate(Experiment = sp$exp, Predictor_set = sp$set)
}) %>%
  transmute(
    Experiment, Predictor_set, question,
    level_r    = rank_biserial,
    level_lo   = rb_lo,
    level_hi   = rb_hi,
    level_pBH  = t_p_adj_BH,
    level_BF   = t_BF10,
    assoc_diff = woman_rho - man_rho,
    assoc_pBH  = fisher_p_adj_BH
  ) %>%
  mutate(
    keep = (level_pBH < .05) | (level_BF > 3) | (assoc_pBH < .05),
    tier = case_when(
      level_pBH < .05 ~ "p_BH < .05",
      level_BF  > 3   ~ "BF10 > 3",
      TRUE            ~ "n.s."
    ),
    tier      = factor(tier, levels = c("p_BH < .05", "BF10 > 3", "n.s.")),
    assoc_sig = assoc_pBH < .05,
    assoc_lab = factor(ifelse(assoc_sig, "p_BH < .05", "n.s."),
                       levels = c("p_BH < .05", "n.s.")),
    Predictor_set = factor(Predictor_set, levels = c(
      "Explicit recall", "Task experience", "Outcome sensitivity",
      "Affective evaluation", "Traits"))
  )

## ---- Exclude gender-referential scales (|r| ~ 1 by construction) ----------
gender_scales <- c("masculinity", "femininity", "GVS")

plot_df <- all_gender %>%
  filter(keep, !question %in% gender_scales) %>%
  arrange(Predictor_set, level_r) %>%
  mutate(question = factor(question, levels = unique(question)))

## ---- Source data for Figure 5 (exact values plotted) ----------------------
write.csv(plot_df, src_path("figure_5_source_data.csv"), row.names = FALSE)

## ---- Aesthetics -----------------------------------------------------------
tier_cols  <- c("p_BH < .05" = "#3B6B9A", "BF10 > 3" = "#8FB0CA", "n.s." = "#CBC9C0")
assoc_cols <- c("p_BH < .05" = "#B5482E", "n.s." = "#CBC9C0")

th <- theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor   = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.major.x = element_line(colour = "grey92", linewidth = .3),
    axis.title.x       = element_text(size = 9,  colour = "grey30"),
    axis.text.x        = element_text(size = 8,  colour = "grey20"),
    axis.text.y        = element_text(size = 9,  colour = "grey20"),  # labels stay readable
    plot.title         = element_text(size = 11, colour = "grey30", hjust = .5),
    strip.placement    = "outside",
    strip.text.y.left  = element_text(angle = 0, size = 9, colour = "grey30"),
    panel.spacing.y    = unit(2, "pt"),
    legend.position    = "none"
  )

## ---- Panel builders -------------------------------------------------------
level_panel <- function(dat, title = NULL, top_labels = FALSE) {
  
  sx <- if (top_labels) {
    scale_x_continuous(
      limits = c(-.65, .65), breaks = c(-.6, -.3, 0, .3, .6),
      sec.axis = dup_axis(
        breaks = c(-.3, -.1, .1, .3),
        labels = c("medium", "small", "small", "medium"),
        name   = NULL))
  } else {
    scale_x_continuous(limits = c(-.65, .65), breaks = c(-.6, -.3, 0, .3, .6))
  }
  
  ggplot(dat, aes(level_r, question, fill = tier)) +
    # effect-size benchmarks (Cohen, 1988; Tomczak & Tomczak, 2014): small = .1, medium = .3
    geom_vline(xintercept = c(-.3, -.1, .1, .3),
               linetype = "dotted", colour = "grey35", linewidth = .5) +
    geom_vline(xintercept = 0, colour = "grey55", linewidth = .4) +
    geom_col(aes(alpha = tier == "n.s."), width = .55, show.legend = FALSE) +
    geom_linerange(aes(xmin = level_lo, xmax = level_hi),
                   linewidth = .35, colour = "grey35") +
    facet_grid(Predictor_set ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_fill_manual(values = tier_cols, drop = FALSE) +
    scale_alpha_manual(values = c(`TRUE` = .4, `FALSE` = 1), guide = "none") +
    sx +
    labs(x = "effect size (r)\n← higher in men | higher in women →",
         y = NULL, title = title) + th +
    theme(axis.text.y        = element_text(size = 9),
          panel.grid.major.x = element_blank(),                 # drop background x-grid on the left
          axis.text.x.top    = element_text(size = 7.5, colour = "grey30", face = "italic"),
          axis.ticks.x.top   = element_line(colour = "grey50", linewidth = .3))
}

assoc_panel <- function(dat, title = NULL) {
  ggplot(dat, aes(assoc_diff, question, fill = assoc_lab)) +
    geom_vline(xintercept = 0, colour = "grey55", linewidth = .4) +
    geom_col(aes(alpha = assoc_lab == "n.s."), width = .55, show.legend = FALSE) +
    facet_grid(Predictor_set ~ ., scales = "free_y", space = "free_y") +
    scale_fill_manual(values = assoc_cols, drop = FALSE) +
    scale_alpha_manual(values = c(`TRUE` = .4, `FALSE` = 1), guide = "none") +
    scale_x_continuous(limits = c(-.65, .65), breaks = c(-.6, -.3, 0, .3, .6)) +
    labs(x = "Δ correlation with choice\n← stronger in men | stronger in women →",
         y = NULL, title = title) + th +
    theme(axis.text.y = element_blank(), strip.text.y = element_blank())
}

## ---- Two clean legends (built once, harvested) ----------------------------
level_leg <- get_legend(
  ggplot(data.frame(tier = factor(c("p_BH < .05","BF10 > 3","n.s."),
                                  levels = c("p_BH < .05","BF10 > 3","n.s."))),
         aes(1, 1, fill = tier)) + geom_col() +
    scale_fill_manual(values = tier_cols, name = "Difference in level") +
    theme_minimal(base_size = 9) +
    theme(legend.position = "bottom", legend.key.size = unit(9, "pt"))
)

assoc_leg <- get_legend(
  ggplot(data.frame(lab = factor(c("p_BH < .05","n.s."),
                                 levels = c("p_BH < .05","n.s."))),
         aes(1, 1, fill = lab)) + geom_col() +
    scale_fill_manual(values = assoc_cols, name = "Difference in prediction") +
    theme_minimal(base_size = 9) +
    theme(legend.position = "bottom", legend.key.size = unit(9, "pt"))
)

## ---- Assemble with patchwork (aligns panels across rows) ------------------
d1 <- plot_df %>% filter(Experiment == "Experiment 1") %>% droplevels()
d2 <- plot_df %>% filter(Experiment == "Experiment 2") %>% droplevels()

lab1 <- wrap_elements(textGrob("Experiment 1", gp = gpar(fontsize = 12, col = "grey30")))
lab2 <- wrap_elements(textGrob("Experiment 2", gp = gpar(fontsize = 12, col = "grey30")))

row1 <- level_panel(d1, "Difference in level", top_labels = TRUE) | assoc_panel(d1, "Difference in prediction")
row2 <- level_panel(d2, top_labels = TRUE)                        | assoc_panel(d2)

legends <- wrap_elements(plot_grid(level_leg, assoc_leg, nrow = 1))

fig5 <- lab1 / row1 / lab2 / row2 / legends +
  plot_layout(heights = c(0.2, 1, 0.2, 1.3, 0.14))

fig5

## ---- Export (short + wide = compact published figure) ---------------------
ggsave(file.path(plots_path, "figure_5.pdf"),
       fig5, width = 9, height = 7, device = cairo_pdf)

## =================================================================
## 4. QUICK CHECKS
## =================================================================
walk(names(gender_results), function(k) {
  cat("\n----", k, "----\n")
  print(gender_results[[k]]$supplementary_table %>%
          filter(t_p_adj_BH < .05 | fisher_p_adj_BH < .05))
})
