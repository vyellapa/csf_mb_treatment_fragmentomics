#!/usr/bin/env Rscript
# LMM + patient-cluster bootstrap harness + motif attenuation analysis for the
# locked-center Zhou size deconvolution (29_size_decov_locked.py).
#
# Reproduces the same statistical machinery already used for topics (23) and
# the crossfit global motif score (21), so the size ratios can sit alongside
# the motif results with directly comparable q-values and bootstrap CIs.
#
# Steps:
#   Step 3  primary LMM + 200 patient-cluster bootstrap on amp_ratio and
#           entropy_ratio
#   Step 4  robustness of the crossfit motif treatment coefficient after
#           adjustment for size. This is not a test of statistical independence;
#           held-out incremental performance is tested in script 35.
#   Step 5  positive control (baseline entropy_ratio vs FRAC), negative
#           control (ratios ~ panel) and FRAC-stratified sensitivity

suppressPackageStartupMessages({
  library(data.table)
  library(lme4)
  library(lmerTest)
})

OUT_DIR <- "data"
PRIMARY_TP <- c("baseline", "mid-chemo", "post-rt")
MB_SUBTYPES <- c("SHH", "G3", "G4", "WNT")
N_BOOT <- 200L
SEED <- 20260713L

meta <- as.data.table(readRDS(file.path(OUT_DIR, "meta.rds")))
ratios <- fread(file.path(OUT_DIR, "size_decov_locked_ratios.tsv"))
panel_map <- fread(file.path(OUT_DIR, "clinical_sample_map.tsv"))[, .(sample, panel)]
scores <- fread(file.path(OUT_DIR, "crossfit_global_motif_scores.tsv"))

ratios <- ratios[qc_pass == TRUE & is.finite(amp_ratio) & is.finite(entropy_ratio)]
d <- merge(ratios, meta, by = "sample")
d <- merge(d, panel_map, by = "sample", all.x = TRUE)
d[is.na(panel), panel := "unknown"]
# CAVEAT: `panel` here is eventual clinical outcome (B=relapsed, C=no progression),
# not a sequencing panel. It is patient-level and therefore collinear with the
# (1|patient) random intercept, so it absorbs only between-patient variance and
# leaves the within-patient timepoint effect essentially unchanged (mid-chemo
# +1.468 with vs +1.500 without). Report it as an outcome covariate, never as a
# technical/batch adjustment.
d[, panel := factor(panel)]

# -------- Step 5a: positive control (baseline ratio vs FRAC) --------
baseline <- d[timepoint == "baseline" & subtype %in% MB_SUBTYPES &
              is.finite(FRAC) & is.finite(amp_ratio) & is.finite(entropy_ratio)]
pc_row <- function(metric) {
  h <- suppressWarnings(cor.test(baseline[[metric]], baseline$FRAC,
                                 method = "spearman"))
  data.table(metric = metric, spearman_rho = unname(h$estimate),
             p = h$p.value, n = nrow(baseline))
}
pos_ctrl <- rbind(pc_row("amp_ratio"), pc_row("entropy_ratio"))
fwrite(pos_ctrl, file.path(OUT_DIR, "size_decov_locked_positive_control.tsv"),
       sep = "\t")

# -------- Step 5b: negative control (ratios ~ panel at baseline) --------
neg_rows <- list()
for (m in c("amp_ratio", "entropy_ratio")) {
  z <- baseline[!is.na(panel)]
  z[, y := get(m)]
  if (nlevels(droplevels(z$panel)) < 2L) next
  fit <- lm(y ~ panel, data = z)
  cf <- coef(summary(fit))
  panel_terms <- grep("^panel", rownames(cf), value = TRUE)
  for (term in panel_terms) {
    neg_rows[[length(neg_rows) + 1L]] <- data.table(
      metric = m, term = term,
      estimate = unname(cf[term, "Estimate"]),
      se = unname(cf[term, "Std. Error"]),
      p = unname(cf[term, "Pr(>|t|)"])
    )
  }
}
neg_ctrl <- rbindlist(neg_rows, fill = TRUE)
fwrite(neg_ctrl, file.path(OUT_DIR, "size_decov_locked_negative_control.tsv"),
       sep = "\t")

# -------- Step 3: primary LMM --------
prim <- d[timepoint %in% PRIMARY_TP & subtype %in% MB_SUBTYPES &
          is.finite(FRAC) & is.finite(TOTAL_COV) & complete.cases(patient)]
prim[, timepoint := factor(timepoint, levels = PRIMARY_TP)]
prim[, subtype := factor(subtype, levels = MB_SUBTYPES)]

fit_ratio <- function(z, metric, patient_col = "patient") {
  z <- copy(z); z[, y := get(metric)]
  form <- as.formula(sprintf(
    "y ~ timepoint + FRAC + TOTAL_COV + subtype + panel + (1 | %s)",
    patient_col))
  tryCatch(
    suppressMessages(suppressWarnings(lmerTest::lmer(
      form, data = z, REML = FALSE,
      control = lmerControl(check.conv.singular = "ignore")))),
    error = function(e) NULL)
}

extract_terms <- function(fit, metric) {
  if (is.null(fit)) return(data.table())
  cf <- coef(summary(fit))
  rows <- list()
  for (term in c("timepointmid-chemo", "timepointpost-rt")) {
    if (!term %in% rownames(cf)) next
    rows[[length(rows) + 1L]] <- data.table(
      metric = metric, term = term,
      estimate = unname(cf[term, "Estimate"]),
      se = unname(cf[term, "Std. Error"]),
      p = unname(cf[term, "Pr(>|t|)"])
    )
  }
  rbindlist(rows)
}

lmm_rows <- rbind(
  extract_terms(fit_ratio(prim, "amp_ratio"), "amp_ratio"),
  extract_terms(fit_ratio(prim, "entropy_ratio"), "entropy_ratio")
)
lmm_rows[, q := p.adjust(p, "BH")]
lmm_rows[, analysis_role := fifelse(
  metric == "amp_ratio", "primary size metric",
  "center-specification sensitivity only")]
fwrite(lmm_rows, file.path(OUT_DIR, "size_decov_locked_lmm.tsv"), sep = "\t")

# -------- Step 3 (cont.): 200 patient-cluster bootstrap on primary LMM --------
patients <- unique(prim$patient)
set.seed(SEED)
boot_rows <- vector("list", N_BOOT * 2L * 2L)
out_i <- 0L
for (b in seq_len(N_BOOT)) {
  draw <- sample(patients, length(patients), replace = TRUE)
  z <- rbindlist(lapply(seq_along(draw), function(i) {
    x <- copy(prim[patient == draw[i]])
    x[, boot_patient := sprintf("b%03d_%03d", b, i)]
    x
  }))
  z[, timepoint := factor(timepoint, levels = PRIMARY_TP)]
  z[, subtype := droplevels(factor(subtype, levels = MB_SUBTYPES))]
  for (m in c("amp_ratio", "entropy_ratio")) {
    fit <- fit_ratio(z, m, patient_col = "boot_patient")
    if (is.null(fit)) next
    cf <- coef(summary(fit))
    for (term in c("timepointmid-chemo", "timepointpost-rt")) {
      if (!term %in% rownames(cf)) next
      out_i <- out_i + 1L
      boot_rows[[out_i]] <- data.table(
        bootstrap = b, metric = m, term = term,
        estimate = unname(cf[term, "Estimate"])
      )
    }
  }
  if (b %% 50L == 0L) cat(sprintf("Ratio bootstrap %d/%d\n", b, N_BOOT))
}
boot <- rbindlist(boot_rows[seq_len(out_i)])
fwrite(boot, file.path(OUT_DIR, "size_decov_locked_bootstrap_draws.tsv"), sep = "\t")

boot_summary <- boot[, .(
  n_boot = .N,
  boot_mean = mean(estimate),
  boot_ci_lo = quantile(estimate, 0.025),
  boot_ci_hi = quantile(estimate, 0.975),
  prop_positive = mean(estimate > 0),
  prop_negative = mean(estimate < 0)
), by = .(metric, term)]
boot_summary <- merge(boot_summary, lmm_rows, by = c("metric", "term"), all.x = TRUE)
fwrite(boot_summary,
       file.path(OUT_DIR, "size_decov_locked_bootstrap_summary.tsv"),
       sep = "\t")

# -------- Step 4: coefficient robustness after size adjustment --------
# A stable treatment coefficient supports nonredundancy with these fitted size
# covariates, but does not establish statistical independence or orthogonality.
scores <- scores[, .(sample, chemo_score, postrt_score)]
m <- merge(prim, scores, by = "sample")

fit_motif <- function(z, score_col, adjust_size, patient_col = "patient") {
  z <- copy(z); z[, y := get(score_col)]
  base_terms <- "timepoint + FRAC + TOTAL_COV + subtype + panel"
  if (adjust_size) base_terms <- paste0(base_terms, " + amp_ratio + entropy_ratio")
  form <- as.formula(sprintf("y ~ %s + (1 | %s)", base_terms, patient_col))
  tryCatch(
    suppressMessages(suppressWarnings(lmerTest::lmer(
      form, data = z, REML = FALSE,
      control = lmerControl(check.conv.singular = "ignore")))),
    error = function(e) NULL)
}

get_beta <- function(fit, term) {
  if (is.null(fit)) return(NA_real_)
  cf <- coef(summary(fit))
  if (term %in% rownames(cf)) unname(cf[term, "Estimate"]) else NA_real_
}

attn_point <- function(z, score_col, tp_term) {
  fu <- fit_motif(z, score_col, adjust_size = FALSE)
  fa <- fit_motif(z, score_col, adjust_size = TRUE)
  bu <- get_beta(fu, tp_term)
  ba <- get_beta(fa, tp_term)
  attn <- if (is.finite(bu) && bu != 0) 1 - ba / bu else NA_real_
  list(beta_unadj = bu, beta_adj = ba, attenuation = attn)
}

attn_rows <- list()
contrasts <- list(
  list(score = "chemo_score", term = "timepointmid-chemo", label = "mid-chemo"),
  list(score = "postrt_score", term = "timepointpost-rt", label = "post-rt")
)
for (ct in contrasts) {
  pt <- attn_point(m, ct$score, ct$term)
  # patient-cluster bootstrap of the attenuation
  set.seed(SEED + match(ct$label, c("mid-chemo","post-rt")))
  attn_boot <- numeric(N_BOOT)
  pts <- unique(m$patient)
  for (b in seq_len(N_BOOT)) {
    draw <- sample(pts, length(pts), replace = TRUE)
    z <- rbindlist(lapply(seq_along(draw), function(i) {
      x <- copy(m[patient == draw[i]])
      x[, boot_patient := sprintf("b%03d_%03d", b, i)]
      x
    }))
    z[, timepoint := factor(timepoint, levels = PRIMARY_TP)]
    z[, subtype := droplevels(factor(subtype, levels = MB_SUBTYPES))]
    bu <- get_beta(fit_motif(z, ct$score, FALSE, "boot_patient"), ct$term)
    ba <- get_beta(fit_motif(z, ct$score, TRUE, "boot_patient"),  ct$term)
    attn_boot[b] <- if (is.finite(bu) && bu != 0) 1 - ba / bu else NA_real_
    if (b %% 50L == 0L) cat(sprintf("Attenuation bootstrap %s %d/%d\n", ct$label, b, N_BOOT))
  }
  attn_rows[[length(attn_rows) + 1L]] <- data.table(
    contrast = ct$label,
    beta_unadj = pt$beta_unadj,
    beta_adj_by_size = pt$beta_adj,
    attenuation_point = pt$attenuation,
    attenuation_boot_median = median(attn_boot, na.rm = TRUE),
    attenuation_ci_lo = quantile(attn_boot, 0.025, na.rm = TRUE),
    attenuation_ci_hi = quantile(attn_boot, 0.975, na.rm = TRUE),
    n_boot = sum(is.finite(attn_boot))
  )
}
attn <- rbindlist(attn_rows)
fwrite(attn, file.path(OUT_DIR, "size_decov_locked_motif_attenuation.tsv"),
       sep = "\t")

# -------- FRAC-stratified sensitivity --------
frac_med <- prim[timepoint == "baseline", median(FRAC, na.rm = TRUE)]
prim[, FRAC_group := ifelse(FRAC >= frac_med, "high", "low")]
frac_rows <- list()
for (m_metric in c("amp_ratio", "entropy_ratio")) {
  for (grp in c("low", "high")) {
    fit <- fit_ratio(prim[FRAC_group == grp], m_metric)
    if (is.null(fit)) next
    e <- extract_terms(fit, m_metric)
    e[, FRAC_group := grp]
    frac_rows[[length(frac_rows) + 1L]] <- e
  }
}
frac_strat <- rbindlist(frac_rows, fill = TRUE)
if (nrow(frac_strat)) frac_strat[, q := p.adjust(p, "BH")]
fwrite(frac_strat, file.path(OUT_DIR, "size_decov_locked_frac_stratified.tsv"),
       sep = "\t")

# -------- Timepoint medians for the abstract --------
tp_summary <- prim[, .(
  n_samples = .N,
  median_amp = median(amp_ratio),
  q25_amp = quantile(amp_ratio, 0.25),
  q75_amp = quantile(amp_ratio, 0.75),
  median_ent = median(entropy_ratio),
  q25_ent = quantile(entropy_ratio, 0.25),
  q75_ent = quantile(entropy_ratio, 0.75)
), by = timepoint][order(timepoint)]
fwrite(tp_summary,
       file.path(OUT_DIR, "size_decov_locked_timepoint_summary.tsv"),
       sep = "\t")

cat("\n=== Positive control ===\n");                         print(pos_ctrl)
cat("\n=== Negative control (panel) ===\n");                 print(neg_ctrl)
cat("\n=== Primary LMM ===\n");                              print(lmm_rows)
cat("\n=== Primary LMM bootstrap summary ===\n");            print(boot_summary)
cat("\n=== Motif score attenuation by size ratios ===\n");   print(attn)
cat("\n=== FRAC-stratified sensitivity ===\n");              print(frac_strat)
cat("\n=== Timepoint medians ===\n");                        print(tp_summary)
