#!/usr/bin/env Rscript
# 14_fraglen_analysis.R
#
# Analysis 2: Fragment length as orthogonal apoptosis readout.
# Run locally after syncing rmds_analysis/fraglen_*.tsv from the cluster.
#
# Tests whether chemotherapy and radiation shift fragment length distributions
# in the same direction and patients as the motif signature.
#
# Inputs:  data/fraglen_summary.tsv    (from 14_fraglen.py)
#          data/fraglen_histogram.tsv  (from 14_fraglen.py)
#          data/transfer_scores_locked.tsv
# Outputs: data/fraglen_lmm.tsv
#          data/fraglen_motif_corr.tsv
#          figures/fraglen_*.pdf

suppressPackageStartupMessages({
  library(data.table)
  library(lme4)
  library(lmerTest)
  library(ggplot2)
  library(patchwork)
})

OUT_DIR <- "data"
FIG_DIR <- "figures"
dir.create(FIG_DIR, showWarnings = FALSE)

MB_SUBTYPES        <- c("SHH", "G3", "G4", "WNT")
TIMEPOINTS_PRIMARY <- c("baseline", "mid-chemo", "post-rt")
TP_PALETTE <- c(baseline = "#4575b4", "mid-chemo" = "#d73027", "post-rt" = "#f46d43")

# ── Load ──────────────────────────────────────────────────────────────────────
fl_raw <- fread(file.path(OUT_DIR, "fraglen_summary.tsv"))
sc     <- fread(file.path(OUT_DIR, "crossfit_global_motif_scores.tsv"))  # patient-held-out scores (script 21); replaced transfer_scores_locked.tsv 2026-10-02
meta   <- as.data.table(readRDS(file.path(OUT_DIR, "meta.rds")))

# Python output is metadata-free now; join here.
meta_keep <- meta[, .(sample, timepoint, subtype, FRAC, TOTAL_COV, patient)]
fl <- merge(fl_raw, meta_keep, by = "sample", all.x = TRUE)

fl[, is_mb     := subtype %in% MB_SUBTYPES]
fl[, timepoint := factor(timepoint, levels = TIMEPOINTS_PRIMARY)]

mb <- fl[is_mb == TRUE & timepoint %in% TIMEPOINTS_PRIMARY & !is.na(patient)]
cat(sprintf("MB samples with fragment length data: %d\n", nrow(mb)))

# ── LMM: treatment effect on fragment length metrics ─────────────────────────
fl_metrics <- c("mean_length", "median_length", "short_frac", "nfr_ratio")
lmm_rows   <- list()

for (metric in fl_metrics) {
  dt <- mb[!is.na(get(metric)) & !is.na(FRAC) & !is.na(TOTAL_COV)]
  if (nrow(dt) < 20) next
  tryCatch({
    fit <- lmer(as.formula(sprintf(
      "%s ~ timepoint + FRAC + TOTAL_COV + (1|patient)", metric)),
      data = dt, REML = FALSE)
    cf <- coef(summary(fit))
    for (tp in c("timepointmid-chemo", "timepointpost-rt")) {
      if (tp %in% rownames(cf)) {
        lmm_rows[[length(lmm_rows) + 1]] <- data.table(
          metric   = metric,
          contrast = sub("timepoint", "", tp),
          estimate = cf[tp, "Estimate"],
          se       = cf[tp, "Std. Error"],
          p        = cf[tp, "Pr(>|t|)"]
        )
      }
    }
  }, error = function(e) message(sprintf("LMM failed for %s: %s", metric, e$message)))
}

lmm_dt <- rbindlist(lmm_rows)
lmm_dt[, q := p.adjust(p, method = "BH")]
cat("\nLMM results (fragment length ~ timepoint + FRAC + TOTAL_COV + (1|patient)):\n")
print(lmm_dt[order(p)])
fwrite(lmm_dt, file.path(OUT_DIR, "fraglen_lmm.tsv"), sep = "\t")

# ── Figure 1: Fragment length summary stats by timepoint ──────────────────────
plots_lmm <- lapply(fl_metrics, function(metric) {
  ggplot(mb[!is.na(get(metric))],
         aes(x = timepoint, y = get(metric), fill = timepoint)) +
    geom_boxplot(outlier.size = 0.7, alpha = 0.75) +
    scale_fill_manual(values = TP_PALETTE) +
    labs(title = metric, x = NULL, y = metric) +
    theme_bw(base_size = 10) +
    theme(legend.position = "none",
          axis.text.x = element_text(angle = 30, hjust = 1))
})
ggsave(file.path(FIG_DIR, "fraglen_by_timepoint.pdf"),
       wrap_plots(plots_lmm, ncol = 2), width = 9, height = 7)

# ── Figure 2: Mean fragment length histogram by timepoint ────────────────────
hist_dt <- tryCatch(fread(file.path(OUT_DIR, "fraglen_histogram.tsv"),
                          header = TRUE),
                    error = function(e) NULL)
if (!is.null(hist_dt)) {
  hist_long <- melt(hist_dt, id.vars = "sample",
                    variable.name = "length", value.name = "count")
  hist_long[, length := as.integer(as.character(length))]
  hist_long <- merge(hist_long,
                     mb[, .(sample, timepoint, patient)],
                     by = "sample", all.x = FALSE)
  # Normalise within sample to fraction
  hist_long[, total := sum(count), by = sample]
  hist_long[, frac := count / total]
  # Mean fraction per timepoint × length
  hist_agg <- hist_long[!is.na(timepoint),
    .(mean_frac = mean(frac, na.rm = TRUE)),
    by = .(timepoint, length)]

  p_hist <- ggplot(hist_agg, aes(length, mean_frac, colour = timepoint)) +
    geom_line(alpha = 0.85, linewidth = 0.6) +
    scale_colour_manual(values = TP_PALETTE) +
    geom_vline(xintercept = c(150, 250), linetype = "dashed",
               colour = "grey50", linewidth = 0.4) +
    annotate("text", x = 100, y = Inf, label = "NFR", vjust = 2, size = 3) +
    annotate("text", x = 200, y = Inf, label = "Mono", vjust = 2, size = 3) +
    labs(title = "Mean fragment length distribution by timepoint (MB)",
         x = "Fragment length (bp)", y = "Mean fraction",
         colour = "Timepoint") +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom")
  ggsave(file.path(FIG_DIR, "fraglen_histogram.pdf"), p_hist,
         width = 8, height = 4.5)
}

# ── Analysis 4-extension: Fragment length delta vs motif score delta ──────────
# Asks: do patients whose motif signature changes most also show the
# largest fragment length shift? Two independent treatment signals.
merged <- merge(mb[, .(sample, patient, timepoint, mean_length,
                        short_frac, nfr_ratio, FRAC)],
                sc[subtype %in% MB_SUBTYPES, .(sample, chemo_score, postrt_score)],
                by = "sample", all = FALSE)

corr_rows <- list()
corr_plots <- list()

for (ct in list(
  list(score = "chemo_score",  fl = "short_frac", tp = "mid-chemo",
       label = "Mid-chemo: motif score vs short frac"),
  list(score = "postrt_score", fl = "short_frac", tp = "post-rt",
       label = "Post-RT: motif score vs short frac")
)) {
  sub <- merged[timepoint %in% c("baseline", ct$tp) &
                !is.na(get(ct$score)) & !is.na(get(ct$fl))]

  per_pt <- sub[, .(
    delta_score = mean(get(ct$score)[timepoint == ct$tp],    na.rm = TRUE) -
                  mean(get(ct$score)[timepoint == "baseline"], na.rm = TRUE),
    delta_fl    = mean(get(ct$fl)[timepoint == ct$tp],       na.rm = TRUE) -
                  mean(get(ct$fl)[timepoint == "baseline"],   na.rm = TRUE)
  ), by = patient][!is.nan(delta_score) & !is.nan(delta_fl)]

  if (nrow(per_pt) < 5) next
  sp <- cor.test(per_pt$delta_score, per_pt$delta_fl,
                 method = "spearman", exact = FALSE)
  corr_rows[[length(corr_rows) + 1]] <- data.table(
    contrast = ct$label, n = nrow(per_pt),
    rho = round(sp$estimate, 3), p = signif(sp$p.value, 3))

  colour_val <- if (ct$tp == "mid-chemo") "#d73027" else "#f46d43"
  corr_plots[[ct$label]] <- ggplot(per_pt, aes(delta_fl, delta_score)) +
    geom_point(alpha = 0.65, colour = colour_val) +
    geom_smooth(method = "lm", se = TRUE, colour = "grey30", linewidth = 0.8) +
    annotate("text", x = Inf, y = -Inf,
             label = sprintf("rho=%.3f, p=%.3g", sp$estimate, sp$p.value),
             hjust = 1.1, vjust = -0.5, size = 3.5) +
    labs(title = ct$label,
         x = expression(Delta * " short frac (<150 bp)"),
         y = expression(Delta * " motif score")) +
    theme_bw(base_size = 11)
}

if (length(corr_rows) > 0) {
  corr_dt <- rbindlist(corr_rows)
  cat("\nMotif score vs fragment length delta correlation:\n"); print(corr_dt)
  fwrite(corr_dt, file.path(OUT_DIR, "fraglen_motif_corr.tsv"), sep = "\t")
}
if (length(corr_plots) > 0) {
  ggsave(file.path(FIG_DIR, "fraglen_motif_correlation.pdf"),
         wrap_plots(corr_plots, ncol = 2), width = 10, height = 4.5)
}

# =============================================================================
# Additions justified by confirmed CSF size-shift (tumor cfDNA shorter)
# =============================================================================

# ── (A) Baseline cross-sectional sanity check ────────────────────────────────
# Confirms the framework: high FRAC → more short fragments at baseline.
baseline_only <- mb[timepoint == "baseline" &
                    !is.na(short_frac) & !is.na(FRAC)]
if (nrow(baseline_only) >= 10) {
  fit_b <- lm(short_frac ~ FRAC, data = baseline_only)
  cf_b <- summary(fit_b)$coefficients
  beta_frac <- cf_b["FRAC", "Estimate"]
  p_frac    <- cf_b["FRAC", "Pr(>|t|)"]
  cat(sprintf("\n(A) Baseline: short_frac ~ FRAC  |  beta=%.3f, p=%.3g, n=%d\n",
              beta_frac, p_frac, nrow(baseline_only)))
  fwrite(data.table(metric = "short_frac", n = nrow(baseline_only),
                    beta_frac = beta_frac, p_frac = p_frac),
         file.path(OUT_DIR, "fraglen_baseline_frac_check.tsv"), sep = "\t")

  p_a <- ggplot(baseline_only, aes(FRAC, short_frac)) +
    geom_point(alpha = 0.5, colour = "#4575b4") +
    geom_smooth(method = "lm", se = TRUE, colour = "grey30") +
    annotate("text", x = Inf, y = -Inf,
             label = sprintf("beta=%.3f, p=%.3g", beta_frac, p_frac),
             hjust = 1.1, vjust = -0.5, size = 3.5) +
    labs(title = "Baseline only: short_frac vs FRAC",
         x = "Tumor fraction (FRAC)", y = "Short fraction (<150 bp)") +
    theme_bw(base_size = 11)
  ggsave(file.path(FIG_DIR, "fraglen_baseline_frac_check.pdf"),
         p_a, width = 5, height = 4)
}

# ── (B) FRAC-stratified within-patient analysis ──────────────────────────────
# Patients where FRAC dropped at mid-chemo are the cleanest test: naive
# size-shift predicts short_frac should DROP too. If it RISES, that's
# apoptosis biology winning over tumor clearance.
stratified_rows <- list()
for (tp in c("mid-chemo", "post-rt")) {
  sub <- mb[timepoint %in% c("baseline", tp) &
            !is.na(short_frac) & !is.na(FRAC)]
  per_pt <- sub[, .(
    delta_short = mean(short_frac[timepoint == tp],    na.rm = TRUE) -
                  mean(short_frac[timepoint == "baseline"], na.rm = TRUE),
    delta_FRAC  = mean(FRAC[timepoint == tp],         na.rm = TRUE) -
                  mean(FRAC[timepoint == "baseline"],   na.rm = TRUE)
  ), by = patient][!is.nan(delta_short) & !is.nan(delta_FRAC)]

  if (nrow(per_pt) < 5) next

  per_pt[, frac_group := fifelse(delta_FRAC < 0, "FRAC_dropped",
                          fifelse(delta_FRAC > 0, "FRAC_rose", "FRAC_unchanged"))]

  for (grp in unique(per_pt$frac_group)) {
    d <- per_pt[frac_group == grp]
    n_pos <- sum(d$delta_short > 0)
    n_neg <- sum(d$delta_short < 0)
    if (n_pos + n_neg < 3) next
    bt <- binom.test(max(n_pos, n_neg), n_pos + n_neg, 0.5)
    wsr <- if (nrow(d) >= 5)
              wilcox.test(d$delta_short, alternative = "two.sided", exact = FALSE)
           else list(p.value = NA_real_)
    stratified_rows[[length(stratified_rows) + 1]] <- data.table(
      contrast        = tp,
      frac_group      = grp,
      n_patients      = nrow(d),
      n_short_up      = n_pos,
      n_short_down    = n_neg,
      median_dshort   = round(median(d$delta_short, na.rm = TRUE), 5),
      sign_test_p     = signif(bt$p.value, 3),
      wilcoxon_p      = signif(wsr$p.value, 3)
    )
  }
}
if (length(stratified_rows) > 0) {
  strat_dt <- rbindlist(stratified_rows)
  cat("\n(B) FRAC-stratified within-patient short_frac change:\n")
  print(strat_dt)
  fwrite(strat_dt, file.path(OUT_DIR, "fraglen_frac_stratified.tsv"), sep = "\t")

  # Figure: short_frac delta by FRAC group
  strat_long <- list()
  for (tp in c("mid-chemo", "post-rt")) {
    sub <- mb[timepoint %in% c("baseline", tp) &
              !is.na(short_frac) & !is.na(FRAC)]
    per_pt <- sub[, .(
      delta_short = mean(short_frac[timepoint == tp],    na.rm = TRUE) -
                    mean(short_frac[timepoint == "baseline"], na.rm = TRUE),
      delta_FRAC  = mean(FRAC[timepoint == tp],         na.rm = TRUE) -
                    mean(FRAC[timepoint == "baseline"],   na.rm = TRUE)
    ), by = patient][!is.nan(delta_short) & !is.nan(delta_FRAC)]
    per_pt[, frac_group := fifelse(delta_FRAC < 0, "FRAC dropped", "FRAC unchanged / rose")]
    per_pt[, contrast := tp]
    strat_long[[tp]] <- per_pt
  }
  strat_all <- rbindlist(strat_long)
  p_b <- ggplot(strat_all, aes(frac_group, delta_short, fill = frac_group)) +
    geom_boxplot(outlier.size = 0.7, alpha = 0.75) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
    facet_wrap(~contrast) +
    scale_fill_manual(values = c("FRAC dropped" = "#d73027",
                                  "FRAC unchanged / rose" = "#4575b4")) +
    labs(title = "Within-patient short_frac change, stratified by FRAC change",
         subtitle = "If size-shift were the only driver, FRAC-dropped patients should show negative delta_short",
         x = NULL, y = "delta short_frac (treatment - baseline)") +
    theme_bw(base_size = 11) +
    theme(legend.position = "none",
          axis.text.x = element_text(angle = 15, hjust = 1))
  ggsave(file.path(FIG_DIR, "fraglen_frac_stratified.pdf"),
         p_b, width = 8, height = 4.5)
}

# ── (C) Residualised short_frac (FRAC-independent signal) ────────────────────
# Build short_frac ~ FRAC from baseline samples only; use it to predict
# expected short_frac for ALL samples; compute residual = observed - expected.
# Per-patient delta_residual at treatment = apoptosis-attributable short shift.
if (exists("fit_b")) {
  mb[, expected_short := predict(fit_b, newdata = mb[, .(FRAC)])]
  mb[, resid_short    := short_frac - expected_short]

  resid_rows <- list()
  for (tp in c("mid-chemo", "post-rt")) {
    sub <- mb[timepoint %in% c("baseline", tp) &
              !is.na(resid_short) & !is.na(FRAC)]
    per_pt <- sub[, .(
      delta_resid = mean(resid_short[timepoint == tp],    na.rm = TRUE) -
                    mean(resid_short[timepoint == "baseline"], na.rm = TRUE)
    ), by = patient][!is.nan(delta_resid) & !is.na(delta_resid)]

    if (nrow(per_pt) < 5) next
    n_pos <- sum(per_pt$delta_resid > 0)
    n_neg <- sum(per_pt$delta_resid < 0)
    bt <- binom.test(max(n_pos, n_neg), n_pos + n_neg, 0.5)
    wsr <- wilcox.test(per_pt$delta_resid, alternative = "two.sided",
                       exact = FALSE)
    resid_rows[[length(resid_rows) + 1]] <- data.table(
      contrast      = tp,
      n_patients    = nrow(per_pt),
      n_resid_up    = n_pos,
      n_resid_down  = n_neg,
      median_dresid = round(median(per_pt$delta_resid, na.rm = TRUE), 5),
      sign_test_p   = signif(bt$p.value, 3),
      wilcoxon_p    = signif(wsr$p.value, 3)
    )
  }
  if (length(resid_rows) > 0) {
    resid_dt <- rbindlist(resid_rows)
    cat("\n(C) FRAC-residualised short_frac (apoptosis component):\n")
    print(resid_dt)
    fwrite(resid_dt, file.path(OUT_DIR, "fraglen_residual_signtest.tsv"), sep = "\t")
  }

  # Figure: residual short_frac trajectory across primary timepoints
  p_c <- ggplot(mb[!is.na(resid_short)],
                aes(timepoint, resid_short, fill = timepoint)) +
    geom_boxplot(outlier.size = 0.7, alpha = 0.75) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
    scale_fill_manual(values = TP_PALETTE) +
    labs(title = "FRAC-residualised short_frac by timepoint",
         subtitle = "Residual = observed - expected_from_baseline_FRAC_model; >0 = apoptosis signal beyond FRAC dilution",
         x = NULL, y = "Residual short_frac") +
    theme_bw(base_size = 11) +
    theme(legend.position = "none")
  ggsave(file.path(FIG_DIR, "fraglen_residual_by_timepoint.pdf"),
         p_c, width = 6, height = 4.5)
}

cat("\nDone.\n")
