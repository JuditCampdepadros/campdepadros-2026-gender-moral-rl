# =============================================================
# extract_phi.R  —  run ONCE on the machine that has the full fits
#
# The hierarchical-RL fits (FIT_HIER_RL_*.Rdata, several GB each) are too
# large for the Zenodo deposit. The analysis only needs the group-level
# posterior object `phi`. This script loads each full fit, pulls out `phi`,
# and saves it as a small .rds that is shipped and that the analysis scripts
# read (via phi_file() in config.R).
# =============================================================

source(here::here("config.R"))

extract_one <- function(fit_path, out_path) {
  if (!file.exists(fit_path)) {
    message("SKIP (fit not found): ", fit_path); return(invisible())
  }
  e <- new.env(); load(fit_path, envir = e)
  if (!exists("phi", envir = e)) stop("No object 'phi' in ", fit_path)
  phi <- get("phi", envir = e)
  saveRDS(phi, out_path)
  message(sprintf("Saved %s  (%.1f MB)", out_path, file.info(out_path)$size / 1e6))
}

extract_one(fit_file("exp1_between"), phi_file("exp1_between"))
extract_one(fit_file("exp2_mixed"),   phi_file("exp2_mixed"))

message("Done. The analysis scripts now read phi via phi_file(); the big .Rdata are no longer needed to reproduce the results.")
