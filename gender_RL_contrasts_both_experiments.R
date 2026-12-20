# =============================================================================
# gender_RL_contrasts_both_experiments.R
# -----------------------------------------------------------------------------
# Unified Experiment 1 + Experiment 2 hierarchical-RL contrast analysis.
# One run produces:
#   - Exp1_paper_figure.pdf/.png   + Exp1_results_table.csv
#   - Exp2_paper_figure.pdf/.png   + Exp2_results_table.csv
#   - Exp1_Exp2_paper_figure.pdf/.png   (combined four-column figure)
#
# Requires rl_contrast_tools.R 
# =============================================================================

rm(list = ls())

library(msm)
library(dplyr)
library(ggplot2)
library(patchwork)

# -----------------------------------------------------------------------------
# PATHS -- resolved from config.R (nothing to edit here).
#   Reads the small extracted group-level posteriors phi_*.rds (see extract_phi.R),
#   not the multi-GB fits. Figures -> outputs/figures, tables -> outputs/tables.
# -----------------------------------------------------------------------------
source(here::here("config.R"))
source(here::here("rl_contrast_tools.R"))   # extract_results(), make_contrast_figure(),
# make_contrast_table(), make_contrast_figure_2exp()

# -----------------------------------------------------------------------------
# MODEL CONSTANTS -- identical across both experiments.
#   useParNames  : parameter order as stored in phi (drives the loop index)
#   param_labels : display labels in the SAME order (index 1 = tau = "Tau", ...)
# -----------------------------------------------------------------------------
useParNames  <- c("tau", "weighting", "LR_M", "LR_S")
param_labels <- c("Tau", "wf", "LR Money", "LR Shock")
lower.bounds <- c(0, 0, 0, 0)
upper.bounds <- c(5, 1, 1, 1)
prior.means  <- c(1, 0.5, 0.5, 0.5)
prior.sds    <- c(3, 0.2, 0.2, 0.2)

contrast_names <- c("Decision-maker W - M", "Target WT - MT", "Target WT - ST",
                    "Target MT - ST", "Interaction WT W - M", "Interaction MT W - M",
                    "Interaction ST W - M")

# -----------------------------------------------------------------------------
# CELL-COLUMN NAMES -- the ONLY thing that differs between the two experiments.
# Fixed order of the 6 cells (do not reorder -- the contrasts below rely on it):
#   [1] Woman x WT   [2] Woman x MT   [3] Woman x ST
#   [4] Man   x WT   [5] Man   x MT   [6] Man   x ST
# Exp 1 (between): confederate FemConf = WT, MaleConf = MT, NotEmb = ST.
# Exp 2 (mixed):   target      Ale     = WT, Ric      = MT, NE     = ST.
# -----------------------------------------------------------------------------
mu_names_exp1 <- function(p) paste0(p, c(".Female_FemConf", ".Female_MaleConf", ".Female_NotEmb",
                                         ".Male_FemConf",   ".Male_MaleConf",   ".Male_NotEmb"), ".mu")
mu_names_exp2 <- function(p) paste0(p, c(".Ale.Woman", ".Ric.Woman", ".NE.Woman",
                                         ".Ale.Man",   ".Ric.Man",   ".NE.Man"), ".mu")

# -----------------------------------------------------------------------------
# Load phi from a fit into an isolated env (so the two fits never clobber).
# -----------------------------------------------------------------------------
load_phi <- function(phi_rds) readRDS(phi_rds)   # small extracted posterior (extract_phi.R)

# -----------------------------------------------------------------------------
# THE SHARED ENGINE.
# Stacks phi slices, builds the 7 contrasts x 4 parameters as posterior
# difference draws (on the group-level location parameter mu) and their
# Savage-Dickey BF10, then returns an all_results table via the tools'
# extract_results(). The EffSize/CrI arguments of extract_results() are passed
# as NULL because it does not use them (it takes the CrI from the raw-difference
# draws itself).
# -----------------------------------------------------------------------------
compute_all_results <- function(phi, mu_names_fun, exp_tag = "", n_prior = 100000) {
  
  rearrangedPhi <- NULL
  for (i in 1:(dim(phi)[3])) rearrangedPhi <- rbind(rearrangedPhi, phi[, , i])
  
  ## NA diagnostic on the mu columns actually used
  used <- unlist(lapply(useParNames, mu_names_fun))
  missing_cols <- setdiff(used, colnames(rearrangedPhi))
  if (length(missing_cols))
    stop("[", exp_tag, "] these expected mu columns are absent from phi: ",
         paste(missing_cols, collapse = ", "))
  na_counts <- colSums(is.na(rearrangedPhi[, used, drop = FALSE]))
  if (any(na_counts > 0))
    message("[", exp_tag, "] NAs present in mu columns (col=count): ",
            paste(sprintf("%s=%d", names(na_counts[na_counts > 0]), na_counts[na_counts > 0]),
                  collapse = ", "),
            "  (dropped via na.omit; check whether sporadic or structural)")
  
  ## Savage-Dickey BF10 = prior density at 0 / posterior density at 0
  sd_bf <- function(post_diff, prior_diff) {
    pd <- density(na.omit(post_diff))
    qd <- density(na.omit(prior_diff))
    exp(log(approx(x = qd$x, y = qd$y, xout = 0)$y) -
          log(approx(x = pd$x, y = pd$y, xout = 0)$y))
  }
  
  Diff <- setNames(vector("list", length(contrast_names)), contrast_names)
  SDR  <- setNames(vector("list", length(contrast_names)), contrast_names)
  for (cn in contrast_names) {
    Diff[[cn]] <- vector("list", length(useParNames))
    SDR[[cn]]  <- vector("list", length(useParNames))
  }
  
  for (k in seq_along(useParNames)) {
    p  <- useParNames[k]
    MU <- lapply(mu_names_fun(p), function(nm) rearrangedPhi[, nm])      # 6 posterior cells
    S  <- lapply(1:6, function(j)                                        # 6 independent prior draws
      rtnorm(n_prior, prior.means[k], prior.sds[k], lower.bounds[k], upper.bounds[k]))
    
    store <- function(cn, post, pri) { Diff[[cn]][[k]] <<- post; SDR[[cn]][[k]] <<- sd_bf(post, pri) }
    
    ## main effect decision-maker: mean(Woman cells) - mean(Man cells)
    store("Decision-maker W - M",
          (MU[[1]] + MU[[2]] + MU[[3]]) / 3 - (MU[[4]] + MU[[5]] + MU[[6]]) / 3,
          (S[[1]]  + S[[2]]  + S[[3]])  / 3 - (S[[4]]  + S[[5]]  + S[[6]])  / 3)
    ## main effect target WT - MT   (cells 1,4 vs 2,5)
    store("Target WT - MT",
          (MU[[1]] + MU[[4]]) / 2 - (MU[[2]] + MU[[5]]) / 2,
          (S[[1]]  + S[[4]])  / 2 - (S[[2]]  + S[[5]])  / 2)
    ## main effect target WT - ST   (cells 1,4 vs 3,6)
    store("Target WT - ST",
          (MU[[1]] + MU[[4]]) / 2 - (MU[[3]] + MU[[6]]) / 2,
          (S[[1]]  + S[[4]])  / 2 - (S[[3]]  + S[[6]])  / 2)
    ## main effect target MT - ST   (cells 2,5 vs 3,6)
    store("Target MT - ST",
          (MU[[2]] + MU[[5]]) / 2 - (MU[[3]] + MU[[6]]) / 2,
          (S[[2]]  + S[[5]])  / 2 - (S[[3]]  + S[[6]])  / 2)
    ## decision-maker x target interactions: Woman - Man WITHIN each target
    store("Interaction WT W - M", MU[[1]] - MU[[4]], S[[1]] - S[[4]])
    store("Interaction MT W - M", MU[[2]] - MU[[5]], S[[2]] - S[[5]])
    store("Interaction ST W - M", MU[[3]] - MU[[6]], S[[3]] - S[[6]])
  }
  
  ## EffSize/CrI args left NULL on purpose (unused by extract_results)
  bind_rows(lapply(contrast_names, function(cn)
    extract_results(cn, Diff[[cn]], NULL, NULL, SDR[[cn]], param_labels)))
}

# -----------------------------------------------------------------------------
# RUN BOTH EXPERIMENTS
# -----------------------------------------------------------------------------
res_exp1 <- compute_all_results(load_phi(phi_file("exp1_between")), mu_names_exp1, exp_tag = "Exp1")
res_exp2 <- compute_all_results(load_phi(phi_file("exp2_mixed")),   mu_names_exp2, exp_tag = "Exp2")

## ---- per-experiment outputs (figures -> outputs/figures, tables -> outputs/tables) ----
make_contrast_figure(res_exp1, exp_label = "Exp1", width = 8, height = 8.5, out_path = OUTPUT_FIG_DIR, bf_opacity = TRUE)
make_contrast_table (res_exp1, exp_label = "Exp1", out_path = OUTPUT_TAB_DIR)

make_contrast_figure(res_exp2, exp_label = "Exp2", width = 8, height = 8.5, out_path = OUTPUT_FIG_DIR, bf_opacity = TRUE)
make_contrast_table (res_exp2, exp_label = "Exp2", out_path = OUTPUT_TAB_DIR)

## ---- combined four-column figure (shared row labels) -----------------------
make_contrast_figure_2exp(res_exp1, res_exp2, width = 12, height = 8.5, out_path = OUTPUT_FIG_DIR,
                          exp_labels = c("Experiment 1", "Experiment 2"),
                          file_label = "Exp1_Exp2")
