# =============================================================================
# rl_contrast_tools.R
# -----------------------------------------------------------------------------
# Shared helpers for the Experiment 1 / Experiment 2 hierarchical-RL contrast
# figure. SOURCE this from the calling script, so both experiments build the 
# SAME table and the SAME figure from one place. It defines:
#
#   extract_results()     -- the RAW DIFFERENCE + its 95% CrI and the parameter range
#   make_contrast_figure()-- the two-panel paper figure:
#                            A = Savage-Dickey BF  ("is there any effect?")
#                            B = raw difference + 95% CrI, opacity scaled by
#                                |log10 BF| (bolder = stronger evidence EITHER
#                                way; faint = inconclusive).
#   make_contrast_table() -- paper-ready results table (CSV) for one experiment
#   make_contrast_figure_2exp() -- both experiments in ONE four-column figure
#                            with a single shared set of row labels, so Exp 1 and
#                            Exp 2 can be compared row-for-row:
#                              A = Exp 1 Savage-Dickey BF
#                              B = Exp 1 raw difference + 95% CrI
#                              C = Exp 2 Savage-Dickey BF
#                              D = Exp 2 raw difference + 95% CrI
# =============================================================================

suppressMessages({ library(dplyr); library(ggplot2); library(patchwork) })

# -----------------------------------------------------------------------------
# Gather one contrast's per-parameter results into a tidy data frame.
# -----------------------------------------------------------------------------
extract_results <- function(prefix_name, Difference, EffSize, CrI, SDR,
                            param_names, ranges = ifelse(param_names == "Tau", 5, 1)) {
  n_par <- length(param_names)
  qd <- function(i, p) as.numeric(quantile(Difference[[i]], p, na.rm = TRUE))
  data.frame(
    Contrast   = prefix_name,
    Parameter  = param_names,
    MeanDiff   = sapply(1:n_par, function(i) mean(Difference[[i]], na.rm = TRUE)),  # RAW difference
    Diff_Lower = sapply(1:n_par, function(i) qd(i, 0.025)),                         # raw-difference 95% CrI
    Diff_Upper = sapply(1:n_par, function(i) qd(i, 0.975)),
    BF         = unlist(SDR),
    range      = ranges,
    row.names = NULL, stringsAsFactors = FALSE
  )
}

# -----------------------------------------------------------------------------
# Single-experiment two-panel figure.
#   width / height : output size in inches (edit here instead of ggsave).
#   note           : figure note (NULL -> sensible default). The difference axis
#                    now just reads "Difference"; the scaling goes in the note.
# -----------------------------------------------------------------------------
make_contrast_figure <- function(all_results, exp_label, out_path,
                                 bf_opacity = TRUE, note = NULL,
                                 width = 8, height = 8.5) {
  param_order <- c("wf", "Tau", "LR Money", "LR Shock")
  cols <- c("wf"="#1D9E75","Tau"="#7F77DD","LR Money"="#BA7517","LR Shock"="#D85A30")
  BK   <- "#2C2C2A"
  contr_order <- c("Decision-maker W - M","Target WT - MT","Target WT - ST",
                   "Target MT - ST","Interaction WT W - M","Interaction MT W - M",
                   "Interaction ST W - M")
  
  d <- all_results %>%
    mutate(Parameter = factor(Parameter, levels = param_order),
           Label = paste(Parameter, "-", Contrast))
  lev <- character(0)
  for (p in param_order) for (cn in contr_order) lev <- c(lev, paste(p, "-", cn))
  lev <- lev[lev %in% d$Label]
  d$Label <- factor(d$Label, levels = rev(lev))
  n <- length(lev); lev_r <- rev(lev)
  cmap <- setNames(as.character(d$Contrast), as.character(d$Label))
  grp_levels <- param_order[param_order %in% unique(as.character(d$Parameter))]
  
  band_df <- do.call(rbind, lapply(seq_along(grp_levels), function(i) {
    r <- which(lev_r %in% d$Label[d$Parameter == grp_levels[i]])
    if (!length(r) || i %% 2 == 1) return(NULL)
    data.frame(ymin = min(r) - 0.5, ymax = max(r) + 0.5)
  }))
  band <- function() if (!is.null(band_df) && nrow(band_df))
    geom_rect(data = band_df, inherit.aes = FALSE,
              aes(xmin = ymin, xmax = ymax, ymin = -Inf, ymax = Inf), fill = "#F4F3EF") else NULL
  
  side_df <- do.call(rbind, lapply(grp_levels, function(p) {
    r <- which(lev_r %in% d$Label[d$Parameter == p]); if (!length(r)) return(NULL)
    data.frame(xpos = mean(r), Parameter = p,
               rng = d$range[d$Parameter == p][1], stringsAsFactors = FALSE)
  }))
  side_lab <- lapply(seq_len(nrow(side_df)), function(i)
    annotate("text", x = side_df$xpos[i], y = -2.35,
             label = paste0(side_df$Parameter[i], "  [0-", side_df$rng[i], "]"),
             angle = 90, colour = unname(cols[side_df$Parameter[i]]), fontface = "bold", size = 3.5))
  
  ## brighter per-row guide lines (so each contrast row has a visible thread)
  thm <- theme_minimal(base_size = 11) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major.y = element_line(colour = "#D7D4CD", linewidth = .45),
          panel.grid.major.x = element_blank(),
          axis.ticks.x = element_line(colour = "grey45", linewidth = .3),
          axis.ticks.length.x = grid::unit(3, "pt"),
          legend.position = "none", plot.title = element_text(size = 12))
  
  thr_lab <- function(yl, yr, l, r, col = BK)
    list(annotate("text", x = Inf, y = yl, label = l, size = 3.4, colour = col, hjust = 1.05, vjust = 1.4),
         annotate("text", x = Inf, y = yr, label = r, size = 3.4, colour = col, hjust = -0.05, vjust = 1.4))
  
  clamp_off <- function(df, v) {
    x <- suppressWarnings(as.numeric(df[[v]]))
    df$voff <- !is.finite(x) | abs(x) > 1
    x[is.finite(x) & x < -1] <- -1; x[is.finite(x) & x > 1] <- 1
    x[x == -Inf] <- -1; x[x == Inf] <- 1
    df$vval <- x; df
  }
  
  dA <- clamp_off(d %>% mutate(vtmp = log10(BF)), "vtmp")
  pA <- ggplot(dA, aes(Label, vval, colour = Parameter)) + band() +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_hline(yintercept = log10(3),   linetype = "dotted", colour = BK) +
    geom_hline(yintercept = log10(1/3), linetype = "dotted", colour = BK) +
    geom_point(data = subset(dA, !voff), size = 2.6) +
    geom_point(data = subset(dA,  voff), shape = 17, size = 2.4) +
    coord_flip(ylim = c(-1, 1), clip = "off") + scale_colour_manual(values = cols) +
    scale_x_discrete(labels = cmap) +
    thr_lab(log10(1/3), log10(3), "no effect", "effect") + side_lab +
    labs(title = "A  Is there any effect?",
         y = expression("Savage-Dickey  " * log[10]~BF[10]), x = NULL) +
    thm + theme(plot.margin = margin(5, 5, 5, 75))
  
  d <- d %>% mutate(fr = MeanDiff/range, flo = Diff_Lower/range, fhi = Diff_Upper/range)
  albf <- abs(log10(d$BF)); fin <- is.finite(albf)
  rg <- range(albf[fin]); sp <- diff(rg)
  al <- if (bf_opacity && sp > 0) 0.20 + 0.80*(albf - rg[1])/sp else rep(1, nrow(d))
  al[!is.finite(al)] <- 0.20
  d$al_pt <- al; d$al_ln <- al          # dots and bars share the same opacity
  pB <- ggplot(d, aes(Label, fr, colour = Parameter)) + band() +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_errorbar(aes(ymin = flo, ymax = fhi, alpha = al_ln), width = 0, linewidth = .8) +
    geom_point(aes(alpha = al_pt), size = 2.4) + coord_flip(ylim = c(-1, 1)) +
    scale_colour_manual(values = cols) + scale_alpha_identity() +
    labs(title = "B  Raw difference (95% CrI)", y = "Difference", x = NULL) +
    thm + theme(axis.text.y = element_blank())
  
  fig <- (pA | pB) + plot_layout(widths = c(1, 1.1))
  if (!is.null(note) && nzchar(note))
    fig <- fig + plot_annotation(caption = note,
                                 theme = theme(plot.caption = element_text(hjust = 0, size = 9, colour = "#555555")))
  ggsave(file.path(out_path, paste0(exp_label, "_paper_figure.pdf")), fig, width = width, height = height)
  ggsave(file.path(out_path, paste0(exp_label, "_paper_figure.png")), fig, width = width, height = height, dpi = 160)
  message("Saved ", exp_label, "_paper_figure.pdf / .png to ", out_path)
  invisible(fig)
}

# -----------------------------------------------------------------------------
# Paper-ready results table.
# -----------------------------------------------------------------------------
make_contrast_table <- function(all_results, exp_label, out_path, digits = 3) {
  param_order <- c("wf", "Tau", "LR Money", "LR Shock")
  contr_order <- c("Decision-maker W - M","Target WT - MT","Target WT - ST",
                   "Target MT - ST","Interaction WT W - M","Interaction MT W - M",
                   "Interaction ST W - M")
  fmt <- function(x) formatC(x, format = "f", digits = digits)
  tab <- all_results %>%
    mutate(Parameter = factor(Parameter, levels = param_order),
           Contrast  = factor(Contrast,  levels = contr_order)) %>%
    arrange(Parameter, Contrast) %>%
    transmute(
      Contrast,
      Parameter = paste0(as.character(Parameter), " [0-", range, "]"),
      `Difference (95% CrI)` = paste0(fmt(MeanDiff), " [", fmt(Diff_Lower), ", ", fmt(Diff_Upper), "]"),
      `Savage-Dickey BF` = formatC(BF, format = "f", digits = 2)
    )
  write.csv(tab, file.path(out_path, paste0(exp_label, "_results_table.csv")), row.names = FALSE)
  message("Saved ", exp_label, "_results_table.csv to ", out_path)
  tab
}

# -----------------------------------------------------------------------------
# Both experiments in ONE figure.
#   * "Experiment 1" header spans panels A,B; "Experiment 2" spans C,D.
#   * Contrast labels repeated on the far-right edge (anchor from both ends).
#   * Brighter per-row guide lines + grey parameter bands.
#   * width / height in inches (edit here, not ggsave).
#   * shared_opacity: one common |log10 BF| opacity scale across both experiments.
# -----------------------------------------------------------------------------
make_contrast_figure_2exp <- function(res1, res2, out_path,
                                      exp_labels = c("Experiment 1", "Experiment 2"),
                                      file_label = "Exp1_Exp2",
                                      bf_opacity = TRUE, shared_opacity = TRUE,
                                      note = NULL, width = 12, height = 8.5) {
  param_order <- c("wf", "Tau", "LR Money", "LR Shock")
  cols <- c("wf"="#1D9E75","Tau"="#7F77DD","LR Money"="#BA7517","LR Shock"="#D85A30")
  BK   <- "#2C2C2A"
  contr_order <- c("Decision-maker W - M","Target WT - MT","Target WT - ST",
                   "Target MT - ST","Interaction WT W - M","Interaction MT W - M",
                   "Interaction ST W - M")
  
  prep <- function(df) df %>%
    mutate(Parameter = factor(Parameter, levels = param_order),
           Label = paste(Parameter, "-", Contrast))
  d1 <- prep(res1); d2 <- prep(res2)
  
  lev <- character(0)
  for (p in param_order) for (cn in contr_order) lev <- c(lev, paste(p, "-", cn))
  present <- union(as.character(d1$Label), as.character(d2$Label))
  lev <- lev[lev %in% present]
  lev_r <- rev(lev)
  d1$Label <- factor(d1$Label, levels = lev_r)
  d2$Label <- factor(d2$Label, levels = lev_r)
  
  lab2contr <- c(setNames(as.character(d1$Contrast), as.character(d1$Label)),
                 setNames(as.character(d2$Contrast), as.character(d2$Label)))
  lab2contr <- lab2contr[!duplicated(names(lab2contr))]; cmap <- lab2contr[lev_r]
  lab2par <- c(setNames(as.character(d1$Parameter), as.character(d1$Label)),
               setNames(as.character(d2$Parameter), as.character(d2$Label)))
  lab2par <- lab2par[!duplicated(names(lab2par))]
  rngmap <- c(setNames(d1$range, as.character(d1$Parameter)),
              setNames(d2$range, as.character(d2$Parameter)))
  rngmap <- rngmap[!duplicated(names(rngmap))]
  grp_levels <- param_order[param_order %in% unname(lab2par[lev_r])]
  left_cols  <- unname(cols[lab2par[lev_r]])   # colour the left contrast labels by parameter
  
  band_df <- do.call(rbind, lapply(seq_along(grp_levels), function(i) {
    r <- which(lev_r %in% names(lab2par)[lab2par == grp_levels[i]])
    if (!length(r) || i %% 2 == 1) return(NULL)
    data.frame(ymin = min(r) - 0.5, ymax = max(r) + 0.5)
  }))
  band <- function() if (!is.null(band_df) && nrow(band_df))
    geom_rect(data = band_df, inherit.aes = FALSE,
              aes(xmin = ymin, xmax = ymax, ymin = -Inf, ymax = Inf), fill = "#F4F3EF") else NULL
  
  side_df <- do.call(rbind, lapply(grp_levels, function(p) {
    r <- which(lev_r %in% names(lab2par)[lab2par == p]); if (!length(r)) return(NULL)
    data.frame(xpos = mean(r), Parameter = p, rng = unname(rngmap[p]), stringsAsFactors = FALSE)
  }))
  side_lab <- lapply(seq_len(nrow(side_df)), function(i)
    annotate("text", x = side_df$xpos[i], y = -3.05,
             label = paste0(side_df$Parameter[i], "  [0-", side_df$rng[i], "]"),
             angle = 90, colour = unname(cols[side_df$Parameter[i]]), fontface = "bold", size = 3.5))
  
  ## brighter per-row guide lines
  thm <- theme_minimal(base_size = 11) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major.y = element_line(colour = "#D7D4CD", linewidth = .45),
          panel.grid.major.x = element_blank(),
          axis.ticks.x = element_line(colour = "grey45", linewidth = .3),
          axis.ticks.length.x = grid::unit(3, "pt"),
          legend.position = "none", plot.title = element_text(size = 10))
  
  thr_lab <- function(yl, yr, l, r, col = BK)
    list(annotate("text", x = Inf, y = yl, label = l, size = 3.2, colour = col, hjust = 1.05, vjust = 1.4),
         annotate("text", x = Inf, y = yr, label = r, size = 3.2, colour = col, hjust = -0.05, vjust = 1.4))
  
  clamp_off <- function(df, v) {
    x <- suppressWarnings(as.numeric(df[[v]]))
    df$voff <- !is.finite(x) | abs(x) > 1
    x[is.finite(x) & x < -1] <- -1; x[is.finite(x) & x > 1] <- 1
    x[x == -Inf] <- -1; x[x == Inf] <- 1
    df$vval <- x; df
  }
  
  if (shared_opacity) {
    a_all <- abs(log10(c(res1$BF, res2$BF))); a_all <- a_all[is.finite(a_all)]
    rg_shared <- if (length(a_all)) range(a_all) else c(0, 1)
  }
  alpha_of <- function(bf) {
    if (!bf_opacity) return(rep(1, length(bf)))
    a <- abs(log10(bf))
    if (shared_opacity) r <- rg_shared else { af <- a[is.finite(a)]; r <- if (length(af)) range(af) else c(0, 1) }
    s <- diff(r)
    out <- if (s > 0) 0.20 + 0.80*(a - r[1])/s else rep(1, length(bf))
    out[!is.finite(out)] <- 0.20
    out
  }
  
  panelA <- function(d, title, show_labels) {
    dA <- clamp_off(d %>% mutate(vtmp = log10(BF)), "vtmp")
    p <- ggplot(dA, aes(Label, vval, colour = Parameter)) + band() +
      geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
      geom_hline(yintercept = log10(3),   linetype = "dotted", colour = BK) +
      geom_hline(yintercept = log10(1/3), linetype = "dotted", colour = BK) +
      geom_point(data = subset(dA, !voff), size = 2.6) +
      geom_point(data = subset(dA,  voff), shape = 17, size = 2.4) +
      coord_flip(ylim = c(-1, 1), clip = "off") + scale_colour_manual(values = cols) +
      scale_x_discrete(labels = cmap) +
      thr_lab(log10(1/3), log10(3), "no effect", "effect") +
      labs(title = title, y = expression("Savage-Dickey  " * log[10]~BF[10]), x = NULL) + thm
    if (show_labels) p <- p + side_lab +
      theme(plot.margin = margin(5, 5, 5, 100),
            axis.text.y = element_text(colour = left_cols))   # colour-coded like the right strip
    else             p <- p + theme(axis.text.y = element_blank(), plot.margin = margin(5, 5, 5, 5))
    p
  }
  panelB <- function(d, title) {
    d <- d %>% mutate(fr = MeanDiff/range, flo = Diff_Lower/range, fhi = Diff_Upper/range,
                      al_pt = alpha_of(BF), al_ln = alpha_of(BF))   # dots and bars share the same opacity
    ggplot(d, aes(Label, fr, colour = Parameter)) + band() +
      geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
      geom_errorbar(aes(ymin = flo, ymax = fhi, alpha = al_ln), width = 0, linewidth = .8) +
      geom_point(aes(alpha = al_pt), size = 2.4) + coord_flip(ylim = c(-1, 1)) +
      scale_colour_manual(values = cols) + scale_alpha_identity() +
      labs(title = title, y = "Difference", x = NULL) +
      thm + theme(axis.text.y = element_blank())
  }
  
  ## right-edge label strip: the contrast names repeated, coloured by parameter,
  ## so the eye can anchor a row from either end.
  rlab_df <- data.frame(Label = factor(lev_r, levels = lev_r),
                        Contrast = unname(cmap[lev_r]),
                        Parameter = factor(unname(lab2par[lev_r]), levels = param_order),
                        stringsAsFactors = FALSE)
  pRlab <- ggplot(rlab_df, aes(Label, 0.02, label = Contrast, colour = Parameter)) +
    geom_text(hjust = 0, size = 3) +
    coord_flip(ylim = c(0, 1), clip = "off") +
    scale_colour_manual(values = cols) + scale_x_discrete() +
    theme_void() + theme(legend.position = "none", plot.margin = margin(5, 62, 5, 2))
  
  pA1 <- panelA(d1, "A  Is there any effect?",      show_labels = TRUE)
  pB1 <- panelB(d1, "B  Raw difference (95% CrI)")
  pA2 <- panelA(d2, "C  Is there any effect?",      show_labels = FALSE)
  pB2 <- panelB(d2, "D  Raw difference (95% CrI)")
  
  ## extra breathing room between Experiment 1 (A,B) and Experiment 2 (C,D).
  ## exp_gap is in points -- raise it for more space; it adds margin on B's
  ## right edge and C's left edge. (Set to 0 for no gap.)
  exp_gap <- 16
  pB1 <- pB1 + theme(plot.margin = margin(5, exp_gap, 5, 5))
  pA2 <- pA2 + theme(plot.margin = margin(5, 5, 5, exp_gap))
  
  hdr <- function(txt) ggplot() + theme_void() +
    annotate("text", x = 0.5, y = 0.5, label = txt, fontface = "bold", size = 4.8) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), clip = "off")
  h1 <- hdr(exp_labels[1]); h2 <- hdr(exp_labels[2])
  
  ## design: headers over each pair (row 1), panels + right label strip (row 2)
  design <- "AABB#\nCDEFG"
  fig <- h1 + h2 + pA1 + pB1 + pA2 + pB2 + pRlab +
    plot_layout(design = design,
                widths  = c(1.35, 1, 1.05, 1, 0.42),
                heights = c(0.07, 1))
  if (!is.null(note) && nzchar(note))   # no figure note by default (you add it yourself)
    fig <- fig + plot_annotation(caption = note,
                                 theme = theme(plot.caption = element_text(hjust = 0, size = 9, colour = "#555555")))
  
  ggsave(file.path(out_path, paste0(file_label, "_paper_figure.pdf")), fig, width = width, height = height)
  ggsave(file.path(out_path, paste0(file_label, "_paper_figure.png")), fig, width = width, height = height, dpi = 160)
  message("Saved ", file_label, "_paper_figure.pdf / .png to ", out_path)
  invisible(fig)
}
