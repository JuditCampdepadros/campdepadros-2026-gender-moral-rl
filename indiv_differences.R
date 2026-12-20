###################################################################################
## 01 - Individual differences in harm-reducing choice
##      Regressions -> Cross-validation -> CV summary tables -> Figure 6
###################################################################################

## =================================================================
## 0. LIBRARIES
## =================================================================
library(dplyr)
library(tidyr)
library(purrr)
library(tibble)
library(stringr)
library(ggplot2)
library(MASS)       # for stepAIC (used inside forward_regression)
library(BAS)        # Bayesian model averaging
library(caret)      # createFolds
library(BayesFactor)
library(openxlsx)

## =================================================================
## 1. PATHS
## =================================================================
source(here::here("config.R"))
source(here::here("helper_functions.R"))

results_path      <- RESULTS_DIR                      # outputs/results
plots_path        <- OUTPUT_FIG_DIR                   # outputs/figures
suppl_path        <- file.path(DATA_ROOT, "outputs")  # file.path(suppl_path,"tables") == outputs/tables
prepared_dfs_file <- file.path(DERIVED_DIR, "prepared_dfs.RData")   # handed to gender_differences.R

dir.create(file.path(suppl_path, "tables"), recursive = TRUE, showWarnings = FALSE)

## =================================================================
## 2. SMALL UTILITIES
## =================================================================

## Format p values
format_p <- function(p) {
  ifelse(is.na(p), NA,
         ifelse(p < 0.001, "< .001",
                formatC(round(p, 3), format = "f", digits = 3)))
}

## Idempotent rescaling of proportion columns (percentage_*) to 0-100.
## Handles multiple columns; only scales a column that is still <= 1.
to_percent <- function(df, cols = grep("^percentage_", names(df), value = TRUE)) {
  for (col in cols) {
    v <- df[[col]]
    if (is.numeric(v) && max(v, na.rm = TRUE) <= 1) df[[col]] <- v * 100
  }
  df
}

## Standardise the gender column name across datasets
standardise_gender <- function(df) {
  if ("Gender" %in% names(df) && !"gender" %in% names(df)) {
    df <- dplyr::rename(df, gender = Gender)
  }
  df
}

## =================================================================
## 3. CORE FUNCTIONS
## =================================================================

## -----------------------------------------------------------------
## 3a. Regression pipeline: frequentist (full + forward) & Bayesian
## -----------------------------------------------------------------
run_question_regression_pipeline <- function(
    df,
    outcome_var,
    id_cols          = c("sub"),
    keep_cols        = c("gender", "target"),
    na_exclude       = NULL,
    scale_predictors = TRUE,
    results_path,
    file_prefix
) {
  
  ## 1. Split predictors vs non-predictors
  predictors_df <- df %>% dplyr::select(-all_of(c(id_cols, outcome_var, keep_cols)))
  other_vars    <- df %>% dplyr::select(all_of(c(outcome_var, keep_cols)))
  
  ## 2. Coerce predictors to numeric
  predictors_num <- predictors_df %>%
    mutate(across(everything(), ~ as.numeric(as.character(.))))
  
  ## 3. Scale predictors
  if (scale_predictors) {
    predictors_num <- predictors_num %>%
      mutate(across(everything(), ~ scale(.)[, 1]))
  }
  
  full_df <- bind_cols(predictors_num, other_vars)
  
  ## 4. Drop predictors with NA problems
  full_df_clean <- if (!is.null(na_exclude)) {
    full_df %>% dplyr::select(-all_of(na_exclude))
  } else full_df
  
  predictor_cols <- setdiff(colnames(full_df_clean), c(outcome_var, keep_cols))
  
  ## 5. Frequentist full model
  lm_formula <- as.formula(paste(outcome_var, "~", paste(predictor_cols, collapse = " + ")))
  lm_fit     <- lm(lm_formula, data = full_df_clean)
  
  freq_R2     <- summary(lm_fit)$r.squared
  freq_adjR2  <- summary(lm_fit)$adj.r.squared
  
  sink(file.path(results_path, paste0(file_prefix, "_full_regression_summary.txt")))
  print(summary(lm_fit))
  sink()
  
  ## 6. Forward regression (BIC)
  res_forward <- forward_regression(
    full_df_clean,
    target_var = outcome_var,
    predictors = predictor_cols,
    criterion  = "BIC"
  )
  
  ## 7. Bayesian regression (BIC prior, beta-binomial(1,1) model prior)
  bayes_df  <- full_df_clean %>% dplyr::select(-all_of(keep_cols))
  res_bayes <- run_bas_for_target(
    bayes_df,
    target_var = outcome_var,
    prior_type = "BIC",
    scale      = FALSE   # already scaled above
  )
  
  bayes_stats <- extract_bayes_stats(res_bayes)
  
  ## 8. Combined freq + Bayes table for the supplement
  final_table <- make_freq_bayes_table(
    lm_fit    = lm_fit,
    res_bayes = res_bayes,
    bf_table  = bayes_stats$bf
  )
  
  write.csv(
    final_table,
    tab_path(paste0(file_prefix, "_regression_freq_bayes_table.csv")),
    row.names = FALSE
  )
  
  list(
    lm               = lm_fit,
    forward          = res_forward,
    bayesian         = res_bayes,
    bayesian_tables  = bayes_stats,
    final_table      = final_table,
    R2               = freq_R2,
    adj_R2           = freq_adjR2,
    bayes_R2         = bayes_stats$R2,
    n                = nobs(lm_fit)
  )
}

## -----------------------------------------------------------------
## 3a-bis. Fit FULL and CONSERVATIVE specifications of state-like model 
##         in one call. Output filenames are derived from file_prefix.
## -----------------------------------------------------------------
run_full_and_conservative <- function(df, circular_cols, file_prefix, ...) {
  
  df_cons <- df %>% dplyr::select(-any_of(circular_cols))
  
  dropped <- intersect(circular_cols, names(df))
  message("[", file_prefix, "] conservative model drops: ",
          paste(dropped, collapse = ", "))
  
  list(
    full = run_question_regression_pipeline(
      df = df, file_prefix = paste0(file_prefix, "_FULL"), ...
    ),
    conservative = run_question_regression_pipeline(
      df = df_cons, file_prefix = paste0(file_prefix, "_CONSERVATIVE"), ...
    ),
    dropped = dropped,
    df_cons = df_cons
  )
}

## -----------------------------------------------------------------
## 3b. Cross-validation (frequentist & Bayesian)
##     Model priors MATCH run_bas_for_target: BIC + beta.binomial(1,1)
## -----------------------------------------------------------------
cv_regression <- function(
    df,
    target,
    drop_cols        = NULL,
    k                = 5,
    seed             = 123,
    scale_predictors = TRUE,
    method           = c("frequentist", "bayesian"),
    prior_type       = "BIC",
    suppl_dir        = NULL,
    file_prefix      = NULL
) {
  
  set.seed(seed)
  method <- match.arg(method)
  
  predictors    <- setdiff(names(df), c(target, drop_cols))
  numeric_preds <- predictors[sapply(df[predictors], is.numeric)]
  
  folds        <- createFolds(seq_len(nrow(df)), k = k)
  fold_results <- vector("list", length(folds))
  fold_metrics <- vector("list", length(folds))
  
  for (i in seq_along(folds)) {
    test_idx  <- folds[[i]]
    train_idx <- setdiff(seq_len(nrow(df)), test_idx)
    
    train_data <- df[train_idx, , drop = FALSE]
    test_data  <- df[test_idx,  , drop = FALSE]
    
    ## Scale WITHIN fold: training statistics applied to the held-out fold,
    ## so the training data never "sees" the test data (no leakage).
    if (scale_predictors && length(numeric_preds) > 0) {
      means <- sapply(train_data[numeric_preds], mean, na.rm = TRUE)
      sds   <- sapply(train_data[numeric_preds], sd,   na.rm = TRUE)
      
      train_data[numeric_preds] <- sweep(train_data[numeric_preds], 2, means, "-")
      train_data[numeric_preds] <- sweep(train_data[numeric_preds], 2, sds,   "/")
      test_data[numeric_preds]  <- sweep(test_data[numeric_preds],  2, means, "-")
      test_data[numeric_preds]  <- sweep(test_data[numeric_preds],  2, sds,   "/")
    }
    
    if (method == "frequentist") {
      fit <- lm(reformulate(predictors, target), data = train_data)
      for (v in predictors) {
        if (is.factor(train_data[[v]])) {
          test_data[[v]] <- factor(test_data[[v]], levels = levels(train_data[[v]]))
        }
      }
      pred <- predict(fit, newdata = test_data)
    }
    
    if (method == "bayesian") {
      fit <- bas.lm(
        reformulate(predictors, target),
        data       = train_data,
        prior      = prior_type,
        modelprior = beta.binomial(1, 1),   # matches run_bas_for_target
        method     = "BAS",
        pivot      = TRUE
      )
      pred <- predict(fit, newdata = test_data, estimator = "BMA")$fit
    }
    
    fold_results[[i]] <- data.frame(
      fold      = i,
      observed  = test_data[[target]],
      predicted = as.numeric(pred)
    )
    
    fold_metrics[[i]] <- list(
      fold = i,
      R2   = cor(test_data[[target]], pred)^2,
      cor  = cor(test_data[[target]], pred),
      RMSE = sqrt(mean((test_data[[target]] - pred)^2)),
      MAE  = mean(abs(test_data[[target]] - pred))
    )
  }
  
  results_df <- bind_rows(fold_results)
  
  ## Overall = pooled across folds (NOT the mean of fold metrics)
  cor_out <- cor(results_df$observed, results_df$predicted)
  RMSE    <- sqrt(mean((results_df$observed - results_df$predicted)^2))
  MAE     <- mean(abs(results_df$observed - results_df$predicted))
  R2      <- cor_out^2
  
  suppl_table <- fold_metrics %>%
    purrr::map_dfr(~ as.data.frame(.x) %>% mutate(fold = as.character(fold))) %>%
    bind_rows(data.frame(
      fold = "Overall",
      R2   = round(R2, 3),
      cor  = round(cor_out, 3),
      RMSE = round(RMSE, 3),
      MAE  = round(MAE, 3)
    ))
  
  if (!is.null(suppl_dir) && !is.null(file_prefix)) {
    write.csv(
      suppl_table,
      file.path(suppl_dir, "tables",
                paste0(file_prefix, "_", method, "_CV_regression.csv")),
      row.names = FALSE
    )
  }
  
  list(
    predictions       = results_df,
    fold_metrics      = fold_metrics,
    cor_out_of_sample = cor_out,
    RMSE = RMSE, MAE = MAE, R2 = R2,
    suppl_table       = suppl_table
  )
}

## -----------------------------------------------------------------
## 3c. Run BOTH CV flavours in one call
## -----------------------------------------------------------------
run_cv_both <- function(df, target = "percentage_harm_reducing", drop_cols,
                        k = 5, seed = 123, suppl_dir = suppl_path, file_prefix) {
  freq <- cv_regression(df, target, drop_cols, k = k, seed = seed,
                        scale_predictors = TRUE, method = "frequentist",
                        suppl_dir = suppl_dir, file_prefix = file_prefix)
  bayes <- cv_regression(df, target, drop_cols, k = k, seed = seed,
                         scale_predictors = TRUE, method = "bayesian",
                         prior_type = "BIC",
                         suppl_dir = suppl_dir, file_prefix = file_prefix)
  stopifnot(nrow(freq$predictions) == nrow(bayes$predictions))
  list(freq = freq, bayes = bayes)
}

## -----------------------------------------------------------------
## 3d. One summary row per predictor set (N derived, never hardcoded)
## -----------------------------------------------------------------
summarise_cv <- function(cv, label) {
  f <- cv$freq$suppl_table  %>% filter(fold == "Overall")
  b <- cv$bayes$suppl_table %>% filter(fold == "Overall")
  
  b_folds <- cv$bayes$suppl_table %>%
    filter(fold != "Overall") %>%
    mutate(R2 = as.numeric(R2))
  
  tibble(
    Predictor_set = label,
    N             = nrow(cv$bayes$predictions),
    Freq_R2       = round(as.numeric(f$R2),   3),
    Freq_r        = round(as.numeric(f$cor),  3),
    Freq_RMSE     = round(as.numeric(f$RMSE), 2),
    Bayes_R2      = round(as.numeric(b$R2),   3),
    Bayes_r       = round(as.numeric(b$cor),  3),
    Bayes_RMSE    = round(as.numeric(b$RMSE), 2),
    R2_fold_range = sprintf("%.2f-%.2f", min(b_folds$R2), max(b_folds$R2))  # ASCII hyphen: Excel-safe
  )
}

## -----------------------------------------------------------------
## 3e. Fisher-z pooling of R2 across models (Exp1 recall: WT/MT/ST)
## -----------------------------------------------------------------
pool_fisher_r2 <- function(r2_vals, ns) {
  r_vals  <- sqrt(r2_vals)
  z_vals  <- atanh(r_vals)
  weights <- ns - 3
  r_mean  <- tanh(weighted.mean(z_vals, w = weights))
  r_mean^2
}

## =================================================================
## 4. DATA
## =================================================================
questions_Exp1      <- read.csv(data_file("questions_Exp1"))      %>% standardise_gender()
questions_Exp2      <- read.csv(data_file("questions_Exp2"))      %>% standardise_gender() %>% to_percent()
questionnaires_Exp2 <- read.csv(data_file("questionnaires_Exp2")) %>% standardise_gender() %>% to_percent()
recall_Exp1         <- read.csv(data_file("recall_Exp1"))         %>% standardise_gender()
recall_Exp2         <- read.csv(data_file("recall_Exp2"))         %>% standardise_gender() %>% to_percent()
sensitivity_Exp2    <- read.csv(data_file("sensitivity_Exp2"))    %>% standardise_gender() %>% to_percent()
feelings_Exp2       <- read.csv(data_file("feelings_Exp2"))       %>% standardise_gender() %>% to_percent()

## ---- Conservative (non-circular) versions --------------------------------
## Excluded: item restating the choice + all "what motivated your choices" items
circular_Exp1 <- c("choose_rewarding", "gaining_money", "prevent_harm",
                   "good_impression", "avoid_video", "moral_beliefs")

circular_Exp2 <- c("choose_rewarding", "gaining_money_conds", "preventing_harm_conds",
                   "good_impression_conds", "avoiding_video_conds") ## moral beliefs not existent in Exp2

questions_Exp1_cons <- questions_Exp1 %>% dplyr::select(-any_of(circular_Exp1))
questions_Exp2_cons <- questions_Exp2 %>% dplyr::select(-any_of(circular_Exp2))

## ---- Recall Exp1 split by target -----------------------------------------
recall_Exp1_WT <- recall_Exp1 %>% filter(target == "WT")
recall_Exp1_MT <- recall_Exp1 %>% filter(target == "MT")
recall_Exp1_ST <- recall_Exp1 %>% filter(target == "ST")

## ---- Gender-only benchmark dfs (binary gender only) -----------------------
gender_Exp1 <- questions_Exp1 %>%
  dplyr::select(sub, gender, percentage_harm_reducing) %>%
  filter(gender %in% c("Man", "Woman"))

gender_Exp2 <- questions_Exp2 %>%
  dplyr::select(sub, gender, percentage_harm_reducing) %>%
  filter(gender %in% c("Man", "Woman"))

## =================================================================
## 5. REGRESSIONS
##    Questions: FULL and CONSERVATIVE (both reported in supplement)
##    Everything else: single model
## =================================================================

## ---- Exp1 questions: FULL + CONSERVATIVE ---------------------------------
res_Exp1 <- run_full_and_conservative(
  df            = questions_Exp1,
  circular_cols = circular_Exp1,
  file_prefix   = "Exp1_task_experience",
  outcome_var   = "percentage_harm_reducing",
  id_cols       = "sub",
  keep_cols     = c("gender", "target"),
  na_exclude    = c("facial_expression", "conflicts_life", "pain_high", "pain_low"), # not present in group ST
  results_path  = results_path
)

res_Exp1_full <- res_Exp1$full
res_Exp1_cons <- res_Exp1$conservative

## ---- Exp2 questions: FULL + CONSERVATIVE ---------------------------------
res_Exp2 <- run_full_and_conservative(
  df            = questions_Exp2,
  circular_cols = circular_Exp2,
  file_prefix   = "Exp2_task_experience",
  outcome_var   = "percentage_harm_reducing",
  id_cols       = "sub",
  keep_cols     = c("gender", "percentage_MT", "percentage_WT", "percentage_ST"),
  na_exclude    = NULL,
  results_path  = results_path
)

res_Exp2_full <- res_Exp2$full
res_Exp2_cons <- res_Exp2$conservative

## Model R2 for the manuscript (full vs conservative)
cat("\nExp1 questions  R2: full =", round(res_Exp1_full$R2, 3),
    "| conservative =", round(res_Exp1_cons$R2, 3), "\n")
cat("Exp2 questions  R2: full =", round(res_Exp2_full$R2, 3),
    "| conservative =", round(res_Exp2_cons$R2, 3), "\n")

## ---- Exp2 traits ----------------------------------------------------------
## NOTE: sex_answer and GVS are dropped as predictors via keep_cols
res_traits_Exp2 <- run_question_regression_pipeline(
  df           = questionnaires_Exp2,
  outcome_var  = "percentage_harm_reducing",
  id_cols      = "sub",
  keep_cols    = c("gender", "percentage_MT", "percentage_WT", "percentage_ST", "sex_answer", "GVS"),
  na_exclude   = NULL,
  results_path = results_path,
  file_prefix  = "Exp2_trait"
)

## ---- Exp2 sensitivity & affective evaluation ------------------------------
res_sensitivity_Exp2 <- run_question_regression_pipeline(
  df           = sensitivity_Exp2,
  outcome_var  = "percentage_harm_reducing",
  id_cols      = "sub",
  keep_cols    = "gender",
  results_path = results_path,
  file_prefix  = "Exp2_outcome_sensitivity"
)

res_feelings_Exp2 <- run_question_regression_pipeline(
  df           = feelings_Exp2,
  outcome_var  = "percentage_harm_reducing",
  id_cols      = "sub",
  keep_cols    = "gender",
  results_path = results_path,
  file_prefix  = "Exp2_affective_evaluation"
)

## ---- Recall: Exp1 (per target) & Exp2 -------------------------------------
res_recall_WT_Exp1 <- run_question_regression_pipeline(
  df = recall_Exp1_WT, outcome_var = "percentage_harm_reducing",
  id_cols = "sub", keep_cols = c("gender", "target", "bias"),
  na_exclude = c("money_confidence", "shock_confidence"), # shock and money confidence not present in WT group
  results_path = results_path, file_prefix = "Exp1_WT_recall"
)

res_recall_MT_Exp1 <- run_question_regression_pipeline(
  df = recall_Exp1_MT, outcome_var = "percentage_harm_reducing",
  id_cols = "sub", keep_cols = c("gender", "target", "bias"),
  na_exclude = "general_confidence", # general confidence not present in MT group
  results_path = results_path, file_prefix = "Exp1_MT_recall"
)

res_recall_ST_Exp1 <- run_question_regression_pipeline(
  df = recall_Exp1_ST, outcome_var = "percentage_harm_reducing",
  id_cols = "sub", keep_cols = c("gender", "target", "bias"),
  na_exclude = "general_confidence", # general confidence not present in ST group
  results_path = results_path, file_prefix = "Exp1_ST_recall"
)

res_recall_Exp2 <- run_question_regression_pipeline(
  df = recall_Exp2, outcome_var = "percentage_harm_reducing",
  id_cols = "sub", keep_cols = "gender",
  na_exclude = NULL,
  results_path = results_path, file_prefix = "Exp2_recall"
)

## ---- Stacked recall table (WT / MT / ST / Exp2) ---------------------------
recall_tables <- list(
  "Recall Exp1 WT" = res_recall_WT_Exp1$final_table,
  "Recall Exp1 MT" = res_recall_MT_Exp1$final_table,
  "Recall Exp1 ST" = res_recall_ST_Exp1$final_table,
  "Recall Exp2"    = res_recall_Exp2$final_table
)

recall_table <- map_dfr(names(recall_tables), function(nm) {
  tbl <- recall_tables[[nm]] %>%
    mutate(across(everything(), as.character))         
  header_row <- tbl[0, ]                                 
  header_row[1, ] <- ""
  header_row$Predictor <- nm
  
  bind_rows(header_row, tbl)
})

write.csv(recall_table,
          tab_path("all_recall_regression_freq_bayes_table.csv"),
          row.names = FALSE)

## =================================================================
## 6. CROSS-VALIDATION  
## =================================================================

## ---- Experiment 1 ---------------------------------------------------------
cv_Exp1_questions <- run_cv_both(
  df        = questions_Exp1_cons,
  drop_cols = c("sub", "gender", "target",
                "facial_expression", "conflicts_life", "pain_high", "pain_low"),
  file_prefix = "Exp1_questions_conservative"
)

cv_Exp1_recall_WT <- run_cv_both(
  df        = recall_Exp1_WT,
  drop_cols = c("sub", "gender", "target", "bias",
                "money_confidence", "shock_confidence"),
  file_prefix = "Exp1_recall_WT"
)

cv_Exp1_recall_MT <- run_cv_both(
  df        = recall_Exp1_MT,
  drop_cols = c("sub", "gender", "target", "bias",
                "general_confidence"),
  file_prefix = "Exp1_recall_MT"
)

cv_Exp1_recall_ST <- run_cv_both(
  df        = recall_Exp1_ST,
  drop_cols = c("sub", "gender", "target", "bias",
                "general_confidence"),
  file_prefix = "Exp1_recall_ST"
)

cv_Exp1_gender <- run_cv_both(
  df          = gender_Exp1,
  drop_cols   = "sub",
  file_prefix = "Exp1_gender"
)

## ---- Experiment 2 ---------------------------------------------------------
cv_Exp2_questions <- run_cv_both(
  df          = questions_Exp2_cons,
  drop_cols   = c("sub", "gender", "percentage_WT", "percentage_MT", "percentage_ST"),
  file_prefix = "Exp2_questions_conservative" # conservative specification only
)

cv_Exp2_recall <- run_cv_both(
  df          = recall_Exp2,
  drop_cols   = c("sub", "gender"),
  file_prefix = "Exp2_recall"
)

cv_Exp2_sensitivity <- run_cv_both(
  df          = sensitivity_Exp2,
  drop_cols   = c("sub", "gender"),
  file_prefix = "Exp2_sensitivity"
)

cv_Exp2_feelings <- run_cv_both(
  df          = feelings_Exp2,
  drop_cols   = c("sub", "gender"),
  file_prefix = "Exp2_feelings"
)

cv_Exp2_traits <- run_cv_both(
  df          = questionnaires_Exp2,
  drop_cols   = c("sub", "gender", "percentage_WT", "percentage_MT", "percentage_ST",
                  "sex_answer", "GVS"),
  file_prefix = "Exp2_questionnaires"
)

cv_Exp2_gender <- run_cv_both(
  df          = gender_Exp2,
  drop_cols   = "sub",
  file_prefix = "Exp2_gender"
)

## =================================================================
## 7. CV SUMMARY TABLES  (one per experiment)
## =================================================================

cv_summary_Exp1 <- bind_rows(
  summarise_cv(cv_Exp1_recall_WT,  "Recall (WT)"),
  summarise_cv(cv_Exp1_recall_MT,  "Recall (MT)"),
  summarise_cv(cv_Exp1_recall_ST,  "Recall (ST)"),
  summarise_cv(cv_Exp1_questions,  "Task experience (conservative)"),
  summarise_cv(cv_Exp1_gender,     "Gender (benchmark)")
)

cv_summary_Exp2 <- bind_rows(
  summarise_cv(cv_Exp2_recall,      "Recall"),
  summarise_cv(cv_Exp2_questions,   "Task experience (conservative)"),
  summarise_cv(cv_Exp2_sensitivity, "Outcome sensitivity"),
  summarise_cv(cv_Exp2_feelings,    "Affective evaluation"),
  summarise_cv(cv_Exp2_traits,      "Traits"),
  summarise_cv(cv_Exp2_gender,      "Gender (benchmark)")
)

write.csv(cv_summary_Exp1, file.path(suppl_path, "tables", "CV_summary_Exp1.csv"), row.names = FALSE)
write.csv(cv_summary_Exp2, file.path(suppl_path, "tables", "CV_summary_Exp2.csv"), row.names = FALSE)

print(cv_summary_Exp1)
print(cv_summary_Exp2)

## =================================================================
## 8. FIGURE 6 - cross-validated R2 by predictor set
## =================================================================

## Pool Exp1 recall across targets (Fisher-z)
recall_Exp1_pooled_R2 <- pool_fisher_r2(
  r2_vals = c(cv_Exp1_recall_WT$bayes$R2,
              cv_Exp1_recall_MT$bayes$R2,
              cv_Exp1_recall_ST$bayes$R2),
  ns      = c(nrow(cv_Exp1_recall_WT$bayes$predictions),
              nrow(cv_Exp1_recall_MT$bayes$predictions),
              nrow(cv_Exp1_recall_ST$bayes$predictions))
)

fig6_df <- bind_rows(
  tibble(Experiment = "Experiment 1",
         Predictor_set = "Explicit recall",
         R2 = recall_Exp1_pooled_R2),
  tibble(Experiment = "Experiment 1",
         Predictor_set = "Task experience",
         R2 = cv_Exp1_questions$bayes$R2),
  tibble(Experiment = "Experiment 1",
         Predictor_set = "Gender (benchmark)",
         R2 = cv_Exp1_gender$bayes$R2),
  
  tibble(Experiment = "Experiment 2",
         Predictor_set = "Explicit recall",
         R2 = cv_Exp2_recall$bayes$R2),
  tibble(Experiment = "Experiment 2",
         Predictor_set = "Task experience",
         R2 = cv_Exp2_questions$bayes$R2),
  tibble(Experiment = "Experiment 2",
         Predictor_set = "Outcome sensitivity",
         R2 = cv_Exp2_sensitivity$bayes$R2),
  tibble(Experiment = "Experiment 2",
         Predictor_set = "Affective evaluation",
         R2 = cv_Exp2_feelings$bayes$R2),
  tibble(Experiment = "Experiment 2",
         Predictor_set = "Traits",
         R2 = cv_Exp2_traits$bayes$R2),
  tibble(Experiment = "Experiment 2",
         Predictor_set = "Gender (benchmark)",
         R2 = cv_Exp2_gender$bayes$R2)
) %>%
  mutate(
    Predictor_set = factor(Predictor_set, levels = c(
      "Explicit recall", "Task experience", "Outcome sensitivity",
      "Affective evaluation", "Traits", "Gender (benchmark)"
    )),
    is_benchmark = Predictor_set == "Gender (benchmark)"
  )

## ---- Figure 6: one hue + solid/dashed = experiment (matches Fig 5) --------
pred_dark   <- "#B04A2C"   # Exp 1
pred_light  <- "#E8A48A"   # Exp 2
bench_dark  <- "#8C8A82"   # gender, Exp 1
bench_light <- "#C9C7C0"   # gender, Exp 2

## ---- Source data for Figure 6 (exact values plotted) ----------------------
write.csv(fig6_df, src_path("figure_6_source_data.csv"), row.names = FALSE)

fig6_df <- fig6_df %>%
  mutate(
    fill_col = case_when(
      is_benchmark & Experiment == "Experiment 1" ~ bench_dark,
      is_benchmark & Experiment == "Experiment 2" ~ bench_light,
      Experiment == "Experiment 1"                ~ pred_dark,
      Experiment == "Experiment 2"                ~ pred_light
    )
  )

fig6 <- ggplot(fig6_df, aes(x = Predictor_set, y = R2)) +
  ## bars carry the true (possibly grey) colour
  geom_col(aes(fill = fill_col),
           position = position_dodge2(width = .7, preserve = "single"),
           width = .65) +
  scale_fill_identity() +
  
  ## invisible layer purely to generate the Exp1/Exp2 legend
  geom_point(aes(colour = Experiment), alpha = 0, show.legend = TRUE) +
  scale_colour_manual(
    values = c("Experiment 1" = pred_dark, "Experiment 2" = pred_light),
    name   = NULL
  ) +
  guides(colour = guide_legend(override.aes = list(alpha = 1, shape = 22, size = 5,
                                                   fill = c(pred_dark, pred_light),
                                                   colour = NA))) +
  
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     expand = expansion(mult = c(0, .06))) +
  labs(x = NULL, y = expression("Cross-validated"~R^2)) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.major.x = element_blank(),
        panel.grid.minor   = element_blank(),
        axis.text.x        = element_text(angle = 25, hjust = 1),
        legend.position    = "bottom",
        legend.key.size    = unit(10, "pt"))

fig6


ggsave(file.path(plots_path, "figure_6.pdf"),
       fig6, width = 7, height = 4.5, device = cairo_pdf)

## =================================================================
## 9. OBJECTS EXPORTED FOR SCRIPT 02
## =================================================================
save(questions_Exp1, questions_Exp2, questionnaires_Exp2,
     recall_Exp1, recall_Exp2, sensitivity_Exp2, feelings_Exp2,
     file = prepared_dfs_file)

