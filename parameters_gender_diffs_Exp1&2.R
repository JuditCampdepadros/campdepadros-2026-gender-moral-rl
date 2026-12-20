rm(list = ls())
library(msm)
library(dplyr)        # <-- was missing: transmute() / %>% are used below
source(here::here("config.R"))   # paths (phi_file, tab_path)

## =====================================================================
##  VERIFY THESE FIRST —
##  Exp1 (between) cells:  <param>.<Gender>_<Target>.mu   Gender∈{Female,Male}
##                         Target: FemConf=WT, MaleConf=MT, NotEmb=ST
##  Exp2 (mixed)  cells:  <param>.<Target>.<Gender>.mu    Gender∈{Woman,Man}
##                         Target: Ale=WT, Ric=MT, NE=ST
##  After loading, run  head(colnames(rp1)) / head(colnames(rp2))  and CONFIRM.
## =====================================================================

useParNames <- c("weighting","tau","LR_M","LR_S")
paramLabels <- c("wf","Tau","LR Money","LR Shock")
lower.bounds <- c(0,0,0,0);   upper.bounds <- c(1,5,1,1)
prior.means  <- c(0.5,1,0.5,0.5); prior.sds <- c(0.2,3,0.2,0.2)
ranges <- upper.bounds - lower.bounds          # wf=1, Tau=5, LR=1 (native units)

load_rp <- function(phi_rds){                     # small extracted posterior (extract_phi.R)
  phi <- readRDS(phi_rds); rp <- NULL
  for (i in 1:(dim(phi)[3])) rp <- rbind(rp, phi[,,i])
  rp
}
rp1 <- load_rp(phi_file("exp1_between"))   # Experiment 1 (between)
rp2 <- load_rp(phi_file("exp2_mixed"))     # Experiment 2 (mixed)

## cell order is ALWAYS: WT.W, MT.W, ST.W, WT.M, MT.M, ST.M
names1 <- function(param) c(
  WT.W = paste0(param,".Female_FemConf.mu"), MT.W = paste0(param,".Female_MaleConf.mu"),
  ST.W = paste0(param,".Female_NotEmb.mu"),  WT.M = paste0(param,".Male_FemConf.mu"),
  MT.M = paste0(param,".Male_MaleConf.mu"),  ST.M = paste0(param,".Male_NotEmb.mu"))
names2 <- function(param) c(
  WT.W = paste0(param,".Ale.Woman.mu"), MT.W = paste0(param,".Ric.Woman.mu"),
  ST.W = paste0(param,".NE.Woman.mu"),  WT.M = paste0(param,".Ale.Man.mu"),
  MT.M = paste0(param,".Ric.Man.mu"),   ST.M = paste0(param,".NE.Man.mu"))

## contrast weights over the 6 cells (same order as above)
w_gender <- c(1,1,1,-1,-1,-1)/3          # Woman - Man, averaged over targets
w_WT     <- c(1,0,0,-1,0,0)              # Woman - Man within WT
w_MT     <- c(0,1,0,0,-1,0)              # Woman - Man within MT
w_ST     <- c(0,0,1,0,0,-1)              # Woman - Man within ST

## posterior draws of a contrast on the RAW parameter scale
contrast_draws <- function(rp, nmfun, param, w){
  mu <- nmfun(param)[c("WT.W","MT.W","ST.W","WT.M","MT.M","ST.M")]
  stopifnot(all(mu %in% colnames(rp)))
  as.numeric(rp[, mu, drop = FALSE] %*% w)
}

## prior draws of the same contrast (shared prior across experiments)
prior_contrast <- function(param_index, w, n = 2e5){
  s <- sapply(1:6, function(k)
    rtnorm(n, prior.means[param_index], prior.sds[param_index],
           lower.bounds[param_index], upper.bounds[param_index]))
  as.numeric(s %*% w)
}

set.seed(1); Ndraw <- 4e4

## between-experiment difference (Exp1 - Exp2) in the SAME contrast, RAW scale.
## Independent samples -> independent posteriors; draw from each, subtract,
## Savage-Dickey BF10 against 0 (prior(0)/post(0)), as in the within-experiment code.
between_exp <- function(param_index, w, label){
  param <- useParNames[param_index]
  g1 <- contrast_draws(rp1, names1, param, w)   # raw draws, Exp1
  g2 <- contrast_draws(rp2, names2, param, w)   # raw draws, Exp2
  
  a_r <- sample(na.omit(g1), Ndraw, TRUE)
  b_r <- sample(na.omit(g2), Ndraw, TRUE)
  delta_r <- a_r - b_r                          # between-experiment difference, raw scale
  
  prior_delta <- prior_contrast(param_index, w) - prior_contrast(param_index, w)
  bf10 <- approx(density(prior_delta)$x, density(prior_delta)$y, xout = 0)$y /
    approx(density(delta_r)$x,     density(delta_r)$y,     xout = 0)$y
  
  data.frame(
    Contrast     = label,
    Parameter    = paramLabels[param_index],
    Range        = ranges[param_index],
    raw_Exp1     = mean(g1, na.rm = TRUE),   # matches S15 Decision-maker W-M
    raw_Exp2     = mean(g2, na.rm = TRUE),   # matches S16 Decision-maker W-M
    Delta_raw    = mean(delta_r),
    Delta_raw_lo = unname(quantile(delta_r, .025)),
    Delta_raw_hi = unname(quantile(delta_r, .975)),
    BF10         = bf10,
    row.names    = NULL)
}

## ---- the migration test: decision-maker gender effect, per parameter --------
res_gender <- do.call(rbind, lapply(1:4, function(p) between_exp(p, w_gender, "Decision-maker gender W-M")))

## sanity check: raw_Exp1 / raw_Exp2 should reproduce the Decision-maker W-M rows
## of your Exp1 / Exp2 results tables (e.g. wf: -0.199 / -0.020; Tau: 0.624 / -1.125).
cat("\n== sanity: per-experiment RAW gender difference (match your results tables) ==\n")
print(res_gender[, c("Parameter","raw_Exp1","raw_Exp2")], row.names = FALSE)

## ---- Table S17 (raw scale) --------------------------------------------------
res_gender_pretty <- res_gender %>%
  transmute(
    Contrast,
    Parameter = paste0(Parameter, " [0-", Range, "]"),
    `Raw diff (Exp 1)` = round(raw_Exp1, 3),
    `Raw diff (Exp 2)` = round(raw_Exp2, 3),
    `ΔΔ raw [95% CrI]` = sprintf("%.3f [%.3f, %.3f]", Delta_raw, Delta_raw_lo, Delta_raw_hi),
    BF10 = round(BF10, 2)
  )
cat("\n== Table S17 (between-experiment gender effect, raw scale) ==\n")
print(res_gender_pretty, row.names = FALSE)

write.csv(res_gender_pretty,
          tab_path("TableS17_between_experiment_gender_raw.csv"),
          row.names = FALSE)

## ---- optional: same test within each target (matched across experiments) ----
# res_WT <- do.call(rbind, lapply(1:4, function(p) between_exp(p, w_WT, "Gender W-M within WT")))
# res_MT <- do.call(rbind, lapply(1:4, function(p) between_exp(p, w_MT, "Gender W-M within MT")))
# res_ST <- do.call(rbind, lapply(1:4, function(p) between_exp(p, w_ST, "Gender W-M within ST")))