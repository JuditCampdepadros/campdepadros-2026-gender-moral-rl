# =============================================================
# helper_functions.R
#
# Self-contained statistical functions used across all
# publication scripts. No external source() calls required.
#
# Functions:
#   Utilities      : se, format_p, standardise_gender
#   Gender diffs   : gender_ttests, compute_corrs_gender, fisher_z_test
#   Regression     : forward_regression, run_bas_for_target,
#                    extract_bayes_stats, make_freq_bayes_table
#   Cross-validation: summarise_cv
#
#   Note: the regression/CV pipeline wrappers (run_question_regression_pipeline,
#   run_full_and_conservative, cv_regression, run_cv_both), run_gender_diff_pipeline,
#   and to_percent are defined in the analysis scripts that use them
#   (indiv_differences.R, gender_differences.R) 
# =============================================================

library(dplyr)
library(tidyr)
library(purrr)
library(tibble)
library(MASS)         # stepAIC
library(BAS)          # Bayesian model averaging
library(caret)        # createFolds
library(BayesFactor)  # ttestBF, correlationBF, extractBF
library(effectsize)   # rank_biserial
library(openxlsx)     # write.xlsx

# =============================================================
# UTILITIES
# =============================================================

#' Standard error
se <- function(x) sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x)))

#' Format p-values APA-style
format_p <- function(p) {
  ifelse(is.na(p), NA,
         ifelse(p < 0.001, "< .001",
                formatC(round(p, 3), format = "f", digits = 3)))
}

#' Harmonise gender column name to lowercase "gender"
standardise_gender <- function(df) {
  if ("Gender" %in% names(df) && !"gender" %in% names(df))
    df <- dplyr::rename(df, gender = Gender)
  df
}

# =============================================================
# GENDER-DIFFERENCE FUNCTIONS
# =============================================================

#' Wilcoxon rank-sum test + Bayesian BF for each variable,
#' comparing Women vs Men. Returns BH-adjusted p-values.
#'
#' @param df  Data frame with a column "Gender" (values "Woman", "Man")
#' @param question_cols  Character vector of column names to test
gender_ttests <- function(df, question_cols) {
  map_df(question_cols, function(q) {
    x <- df[[q]][df$Gender == "Woman"]
    y <- df[[q]][df$Gender == "Man"]
    n_w <- sum(!is.na(x))
    n_m <- sum(!is.na(y))

    w_res     <- wilcox.test(x, y, paired = FALSE)
    t_stat    <- w_res$statistic
    df_val    <- NA
    p_val     <- w_res$p.value
    mean_diff <- median(x, na.rm = TRUE) - median(y, na.rm = TRUE)

    bf_res <- tryCatch({
      x_bf <- x[!is.na(x)]; y_bf <- y[!is.na(y)]
      if (length(x_bf) < 2 || length(y_bf) < 2) return(NA_real_)
      if (sd(x_bf) == 0   || sd(y_bf) == 0)     return(NA_real_)
      as.numeric(extractBF(ttestBF(x = x_bf, y = y_bf, paired = FALSE))$bf)
    }, error = function(e) NA_real_)

    tibble(variable = q, test_type = "Wilcoxon",
           t_stat = t_stat, df = df_val, p_value = p_val,
           mean_diff = mean_diff, BF10 = bf_res,
           n_woman = n_w, n_man = n_m)
  }) %>%
    mutate(p_adj_BH = p.adjust(p_value, method = "BH"))
}


#' Spearman correlation of each predictor with prosocial behaviour,
#' computed separately for each gender.
#'
#' @param df         Data frame; must contain gender_col and pro_cols
#' @param gender_col Column name for gender (default "Gender")
#' @param qs_cols    Character vector of predictor column names
#' @param pro_cols   Column name(s) for the prosocial outcome (default "percentage_prosocial")
compute_corrs_gender <- function(df, gender_col = "Gender",
                                 qs_cols, pro_cols = "percentage_prosocial") {
  pro_cols <- as.character(pro_cols)

  map_df(unique(df[[gender_col]]), function(g) {
    df_g <- df[df[[gender_col]] == g, ]
    map_df(qs_cols, function(q) {
      map_df(pro_cols, function(pcol) {
        n_corr <- sum(!is.na(df_g[[q]]) & !is.na(df_g[[pcol]]))
        if (n_corr < 3) {
          return(tibble(gender = g, question = q, pro_var = pcol,
                        method = NA, corr = NA, p = NA, BF10 = NA, n = n_corr))
        }
        corr_res <- tryCatch(
          cor.test(df_g[[q]], df_g[[pcol]], method = "spearman"),
          error = function(e) NULL)
        bf_res <- tryCatch({
          xr <- rank(df_g[[q]]); yr <- rank(df_g[[pcol]])
          as.numeric(extractBF(correlationBF(x = xr, y = yr))$bf)
        }, error = function(e) NA)

        tibble(gender = g, question = q, pro_var = pcol,
               method = "spearman",
               corr = if (!is.null(corr_res)) corr_res$estimate else NA,
               p    = if (!is.null(corr_res)) corr_res$p.value  else NA,
               BF10 = bf_res, n = n_corr)
      })
    })
  }) %>%
    group_by(gender, pro_var) %>%
    mutate(p_corrected = p.adjust(p, method = "BH")) %>%
    ungroup()
}


#' Fisher z-test comparing two Spearman correlations.
#' Returns a one-row tibble with z_diff and p_diff.
fisher_z_test <- function(r1, n1, r2, n2) {
  if (any(is.na(c(r1, r2, n1, n2))))  return(tibble(z_diff = NA_real_, p_diff = NA_real_))
  if (n1 < 4 || n2 < 4)               return(tibble(z_diff = NA_real_, p_diff = NA_real_))
  if (abs(r1) >= 1 || abs(r2) >= 1)   return(tibble(z_diff = NA_real_, p_diff = NA_real_))
  z1 <- atanh(r1); z2 <- atanh(r2)
  se_z <- sqrt(1 / (n1 - 3) + 1 / (n2 - 3))
  z  <- (z1 - z2) / se_z
  p  <- 2 * (1 - pnorm(abs(z)))
  tibble(z_diff = z, p_diff = p)
}

# =============================================================
# REGRESSION FUNCTIONS
# =============================================================

#' BIC-guided forward stepwise regression.
#' Returns list(model, coefs).
forward_regression <- function(df_scaled, target_var, predictors,
                                id_col = NULL, criterion = "BIC") {
  null_formula <- as.formula(paste(target_var, "~ 1"))
  full_formula <- as.formula(paste(target_var, "~",
                                   paste(predictors, collapse = "+")))
  null_model <- lm(null_formula, data = df_scaled)
  full_model <- lm(full_formula, data = df_scaled)

  n <- nrow(df_scaled)
  k <- ifelse(tolower(criterion) == "bic", log(n), 2)

  step_model <- stepAIC(null_model,
                        scope = list(lower = null_model, upper = full_model),
                        direction = "forward", k = k, trace = FALSE)

  coef_df <- as.data.frame(summary(step_model)$coefficients)
  coef_df$predictor <- rownames(coef_df)

  if (all(coef_df$predictor == "(Intercept)")) {
    coef_df <- data.frame(target = target_var, predictor = NA,
                          beta = NA, SE = NA, t = NA, p = NA,
                          model_type = "null")
  } else {
    coef_df <- coef_df[coef_df$predictor != "(Intercept)", ] %>%
      dplyr::rename(beta = Estimate, SE = `Std. Error`,
                    t = `t value`, p = `Pr(>|t|)`)
  }
  list(model = step_model, coefs = coef_df)
}


#' Bayesian model averaging via BAS package.
#' Uses BIC prior + beta-binomial(1,1) model prior.
#'
#' @param df         Data frame (predictors + target; no ID column)
#' @param target_var Outcome column name
#' @param prior_type BAS prior type (default "BIC")
#' @param id_col     ID column to drop (NULL if already removed)
#' @param scale      If TRUE, scale non-target numeric predictors
run_bas_for_target <- function(df, target_var,
                                prior_type = "BIC",
                                id_col = NULL, scale = FALSE) {
  if (!target_var %in% colnames(df))
    stop(target_var, " not found in df")

  if (!is.null(id_col) && id_col %in% colnames(df))
    df <- df[, colnames(df) != id_col, drop = FALSE]

  if (scale) {
    num_cols <- sapply(df, is.numeric)
    num_cols[target_var] <- FALSE
    df[, num_cols] <- scale(df[, num_cols])
  }

  predictors <- setdiff(colnames(df), target_var)
  formula    <- as.formula(paste(target_var, "~",
                                  paste(predictors, collapse = "+")))

  fit <- bas.lm(formula = formula, data = df,
                prior = prior_type,
                modelprior = beta.binomial(1, 1),
                method = "BAS", pivot = TRUE)

  list(fit = fit, scaled_data = df)
}


#' Extract BF-inclusion table, posterior coefficient CrI, and Bayesian R²
#' from a run_bas_for_target() result.
extract_bayes_stats <- function(res) {
  fit     <- res$fit
  n_preds <- length(fit$namesx)
  PIP     <- numeric(n_preds)
  BF_incl <- numeric(n_preds)
  PIP[1]  <- 1; BF_incl[1] <- 1

  for (j in 2:n_preds) {
    idx         <- j - 1
    models_incl <- sapply(fit$which, function(x) idx %in% x)
    models_excl <- !models_incl
    P_post_incl <- sum(fit$postprobs[models_incl])
    P_post_excl <- sum(fit$postprobs[models_excl])
    P_prior_incl <- sum(fit$priorprobs[models_incl])
    P_prior_excl <- sum(fit$priorprobs[models_excl])
    PIP[j]     <- P_post_incl
    BF_incl[j] <- (P_post_incl / P_post_excl) /
      (P_prior_incl / P_prior_excl)
  }

  bf_table   <- data.frame(Predictor = fit$namesx,
                            PIP = PIP, BF_inclusion = BF_incl)
  fit_coef   <- coefficients(fit)
  ci_mat     <- as.matrix(confint(fit_coef))
  coef_table <- data.frame(Predictor = rownames(ci_mat),
                            Mean = ci_mat[, 3],
                            CrI_low = ci_mat[, 1], CrI_high = ci_mat[, 2])
  bayes_R2   <- sum(fit$R2 * fit$postprobs)

  list(bf = bf_table, coef = coef_table, R2 = bayes_R2)
}


#' Combine frequentist and Bayesian regression results into one tidy table.
make_freq_bayes_table <- function(lm_fit, res_bayes, bf_table) {
  freq <- as.data.frame(summary(lm_fit)$coefficients)
  freq$Predictor <- rownames(freq); rownames(freq) <- NULL
  freq <- freq %>%
    dplyr::rename(beta = Estimate, SE = `Std. Error`,
                  t = `t value`, p = `Pr(>|t|)`) %>%
    mutate(Predictor = ifelse(Predictor == "(Intercept)", "Intercept", Predictor))

  fit_coef   <- coefficients(res_bayes$fit)
  ci_mat     <- as.matrix(confint(fit_coef))
  bayes_coef <- data.frame(Predictor = rownames(ci_mat),
                            Mean     = ci_mat[, 3],
                            CrI_low  = ci_mat[, 1],
                            CrI_high = ci_mat[, 2])

  out <- freq %>%
    dplyr::left_join(bayes_coef, by = "Predictor") %>%
    dplyr::left_join(bf_table,   by = "Predictor")

  out <- out[, c("Predictor", setdiff(names(out), "Predictor"))]

  cols_to_round <- c("beta", "SE", "t", "Mean", "CrI_low", "CrI_high", "PIP")
  out[cols_to_round] <- lapply(out[cols_to_round], function(x) round(x, 3))

  out$p <- ifelse(out$p < .001, "< .001", sprintf("%.3f", out$p))
  out$BF_inclusion <- sapply(out$BF_inclusion, function(x) {
    if (!is.na(x) && x >= 1000) sprintf("%.3e", x) else round(x, 3)
  })
  out
}


#' Summarise cross-validation results into one row per predictor set.
summarise_cv <- function(cv, label) {
  f <- cv$freq$suppl_table  %>% filter(fold == "Overall")
  b <- cv$bayes$suppl_table %>% filter(fold == "Overall")
  b_folds <- cv$bayes$suppl_table %>%
    filter(fold != "Overall") %>%
    mutate(R2 = as.numeric(R2))

  tibble(Predictor_set = label,
         N             = nrow(cv$bayes$predictions),
         Freq_R2       = round(as.numeric(f$R2),   3),
         Freq_r        = round(as.numeric(f$cor),  3),
         Freq_RMSE     = round(as.numeric(f$RMSE), 2),
         Bayes_R2      = round(as.numeric(b$R2),   3),
         Bayes_r       = round(as.numeric(b$cor),  3),
         Bayes_RMSE    = round(as.numeric(b$RMSE), 2),
         R2_fold_range = sprintf("%.2f\u2013%.2f",
                                 min(b_folds$R2), max(b_folds$R2)))
}


#' Fisher-z pooling of R² across independently fitted models
#' (used to pool Exp1 recall across WT / MT / ST target groups).
pool_fisher_r2 <- function(r2_vals, ns) {
  r_vals <- sqrt(r2_vals)
  z_vals <- atanh(r_vals)
  r_mean <- tanh(weighted.mean(z_vals, w = ns - 3))
  r_mean^2
}
