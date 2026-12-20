# =============================================================
# config.R  —  source of all paths
#
# LAYOUT (scripts and data are siblings):
#   Manuscript_Gender/
#   ├── Manuscript_Scripts_GitHub/  <- PROJECT_ROOT (this repo; code only)
#   │   ├── .here                   <- locks here() to this folder
#   │   ├── config.R
#   │   └── ...scripts...
#   └── Manuscript_Data_Zenodo/     <- DATA_ROOT (Zenodo deposit: inputs + outputs)
#       ├── inputs/              
#       └── outputs/
#           ├── figures/
#           ├── tables/
#           └── source_data/        values behind figures
#
# HOW TO USE
#   At the top of every script:
#       source(here::here("config.R"))
#   Then use the helpers:
#       data_file("name")     -> full path to a registered input CSV
#       fig_path("name.pdf")  -> outputs/figures/name.pdf
#       tab_path("name.csv")  -> outputs/tables/name.csv
#       src_path("name.csv")  -> outputs/source_data/name.csv
#       results_path("x.rds") -> outputs/results/x.rds
#
#   Moving laptop <-> server: as long as the two sibling folders
#   travel together, no edits needed here.
# =============================================================

library(here)
here::i_am("config.R")          # re-anchor on the repo, regardless of launch dir

# ---- 1. Roots ----------------------------------------------------
PROJECT_ROOT <- here::here()
DATA_ROOT    <- file.path(dirname(PROJECT_ROOT), "Manuscript_Data_Zenodo")
DATA_DIR    <- file.path(DATA_ROOT, "data")       # primary/collected
DERIVED_DIR <- file.path(DATA_ROOT, "derived")    # produced by scripts

# ---- 2. Output sub-folders (in the Zenodo deposit; created on first use) ----
OUTPUT_FIG_DIR <- file.path(DATA_ROOT, "outputs", "figures")
OUTPUT_TAB_DIR <- file.path(DATA_ROOT, "outputs", "tables")
OUTPUT_SRC_DIR <- file.path(DATA_ROOT, "outputs", "source_data")
RESULTS_DIR    <- file.path(DATA_ROOT, "outputs", "results")   

for (d in c(OUTPUT_FIG_DIR, OUTPUT_TAB_DIR, OUTPUT_SRC_DIR, RESULTS_DIR, DERIVED_DIR)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

# ---- 2b. Model fits and extracted group-level posteriors ----------
# The full hierarchical-RL fits are large (GBs) and are NOT part of the
# Zenodo deposit. Run extract_phi.R once to pull the group-level posterior
# `phi` out of each fit into a small .rds; those .rds ARE shipped and are
# what the analysis scripts read.
MODEL_FITS_DIR <- file.path(DATA_ROOT, "model_fits")   # big .Rdata fits (local only)

FITS <- list(
  exp1_between = file.path(MODEL_FITS_DIR, "FIT_HIER_RL_M2OUT_6hyperSepUpdate_JuditBetween.Rdata"),
  exp2_mixed   = file.path(MODEL_FITS_DIR, "FIT_HIER_RL_M2OUT_2hyperSepUpdate_JuditMixed.Rdata")
)
PHI <- list(   # small extracted posteriors (shipped in derived/; produced by extract_phi.R)
  exp1_between = file.path(DERIVED_DIR, "phi_exp1_between.rds"),
  exp2_mixed   = file.path(DERIVED_DIR, "phi_exp2_mixed.rds")
)
fit_file <- function(name) {
  if (!name %in% names(FITS)) stop("Unknown fit '", name, "'. Registered: ", paste(names(FITS), collapse = ", "))
  FITS[[name]]
}
phi_file <- function(name) {
  if (!name %in% names(PHI)) stop("Unknown phi '", name, "'. Registered: ", paste(names(PHI), collapse = ", "))
  PHI[[name]]
}

# ---- 3. Registered input datasets --------------------------------
# Add every input file here so scripts never embed raw paths.
DATASETS <- list(
  # Choices (trial-level)
  both_datasets                          = file.path(DATA_DIR, "both_datasets.csv"),
  
  # Bayesian GLMM results (written by glmm_choices_model_fits.R, read by figure_3.R)
  glmm_bayesian_full                     = file.path(DATA_ROOT, "outputs", "tables", "glmm_choices_bayesian.csv"),  
  
  # RL model parameter contrasts (pre-computed posterior summaries)
  Exp1_all_parameters_table_full_posterior = file.path(DATA_ROOT, "outputs", "tables", "Exp1_all_parameters_table_full_posterior.csv"),
  Exp2_all_parameters_table_full_posterior = file.path(DATA_ROOT, "outputs", "tables", "Exp2_all_parameters_table_full_posterior.csv"),
 
  # Parameter identifiability (posterior correlations)
  posterior_param_correlations             = file.path(DATA_ROOT, "outputs", "tables", "posterior_param_correlations.csv"),
  
  # Individual-differences inputs
  questions_Exp1                         = file.path(DATA_DIR, "Exp1_task_experience.csv"),
  questions_Exp2                         = file.path(DATA_DIR, "Exp2_task_experience.csv"),
  questionnaires_Exp2                    = file.path(DATA_DIR, "Exp2_trait.csv"),
  recall_Exp1                            = file.path(DATA_DIR, "Exp1_recall.csv"),
  recall_Exp2                            = file.path(DATA_DIR, "Exp2_recall.csv"),
  sensitivity_Exp2                       = file.path(DATA_DIR, "Exp2_outcome_sensitivity.csv"),
  feelings_Exp2                          = file.path(DATA_DIR, "Exp2_affective_evaluation.csv")
)

# ---- 4. Path helpers ---------------------------------------------
data_file <- function(name) {
  if (!name %in% names(DATASETS))
    stop("Unknown dataset '", name, "'. Registered: ",
         paste(names(DATASETS), collapse = ", "))
  DATASETS[[name]]
}

fig_path     <- function(...) file.path(OUTPUT_FIG_DIR, ...)
tab_path     <- function(...) file.path(OUTPUT_TAB_DIR, ...)
src_path     <- function(...) file.path(OUTPUT_SRC_DIR, ...)
results_path <- function(...) file.path(RESULTS_DIR, ...)

# ---- 5. Shared aesthetics ----------------------------------------
# Consistent colours used across all figures
COLOR_GENDER  <- c("Woman" = "#C25F6E", "Man" = "#5696AD")

# ---- 6. Quick sanity check (interactive only) --------------------
if (interactive()) {
  message("PROJECT_ROOT : ", PROJECT_ROOT)
  message("DATA_DIR     : ", DATA_DIR)
  message("  data dir exists: ", dir.exists(DATA_DIR))
  for (nm in names(DATASETS)) {
    ok <- file.exists(DATASETS[[nm]])
    message(sprintf("  [%s] %-45s  %s",
                    ifelse(ok, "OK    ", "MISSING"),
                    nm, DATASETS[[nm]]))
  }
}