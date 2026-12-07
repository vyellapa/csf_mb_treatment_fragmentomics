#!/usr/bin/env Rscript
# Honest patient-held-out validation of a whole-genome 5' 4-mer treatment score.
# Every patient's samples stay in one fold. Motif weights and standardization are
# learned from the other folds only, then applied to every held-out longitudinal
# sample from that patient. This avoids the feature-selection/resubstitution
# problem in the historical top-bin rMDS score.

suppressPackageStartupMessages({
  library(data.table)
  library(lme4)
  library(lmerTest)
})

OUT_DIR <- "data"
N_FOLDS <- 5L
N_BOOT <- 1000L
SEED <- 20260713L
MB_SUBTYPES <- c("SHH", "G3", "G4", "WNT")
PRIMARY_TP <- c("baseline", "mid-chemo", "post-rt")

meta <- as.data.table(readRDS(file.path(OUT_DIR, "meta.rds")))
m5 <- readRDS(file.path(OUT_DIR, "motif5_mat.rds"))
clinical <- fread(file.path(OUT_DIR, "clinical_sample_map.tsv"))
panel_by_patient <- unique(clinical[, .(patient, panel)])

# Stable CLR representation of the global motif distribution. The source files
# contain frequencies, so a small fixed pseudocount is preferable to a
# sample-depth-dependent count pseudocount.
freq <- m5 / rowSums(m5)
log_freq <- log(freq + 1e-8)
clr <- log_freq - rowMeans(log_freq)

primary <- meta[
  subtype %in% MB_SUBTYPES & timepoint %in% PRIMARY_TP &
    !is.na(patient) & !is.na(FRAC) & !is.na(TOTAL_COV) & sample %in% rownames(clr)
]
sample_panel <- unique(clinical[, .(sample, panel)])
primary <- merge(primary, sample_panel, by = "sample", all.x = TRUE)
primary[is.na(panel), panel := "unknown"]
primary[, timepoint := factor(timepoint, levels = PRIMARY_TP)]
primary[, subtype := factor(subtype, levels = MB_SUBTYPES)]
# NOTE: `panel` is eventual clinical outcome (B=relapsed, C=no progression), not a sequencing
# panel. It is carried through for the outcome analysis (script 49) but, since 2026-10-01, is
# not a covariate in weight learning.
primary[, panel := factor(panel)]

all_mb <- meta[
  subtype %in% MB_SUBTYPES & !is.na(patient) & sample %in% rownames(clr)
]
all_mb <- merge(all_mb, sample_panel, by = "sample", all.x = TRUE)
all_mb[is.na(panel), panel := "unknown"]
all_mb[, panel := factor(panel)]

# Balanced deterministic patient folds. Stratification uses only baseline-known
# subgroup and availability pattern, never motif values or outcomes. Eventual outcome (panel)
# was a stratum and a covariate until 2026-10-01; it is now carried only for the downstream
# outcome analysis (script 49) and enters neither the folds nor the per-motif models.
patient_info <- primary[, .(
  subtype = as.character(subtype[1L]),
  has_mid = any(timepoint == "mid-chemo"),
  has_post = any(timepoint == "post-rt")
), by = patient]
patient_info <- merge(patient_info, panel_by_patient, by = "patient", all.x = TRUE)
patient_info[is.na(panel), panel := "unknown"]
patient_info[, stratum := paste(subtype, has_mid, has_post, sep = "|")]
FOLD_FILE <- file.path(OUT_DIR, "crossfit_patient_folds.tsv")
if (file.exists(FOLD_FILE) && Sys.getenv("REDRAW_FOLDS") != "1") {
  # Reuse the fold assignment of the manuscript. The draw below depends on the sort order of
  # patient IDs, which the pseudonyms in this repository do not preserve; set REDRAW_FOLDS=1
  # (or delete the file) to draw new folds.
  published <- fread(FOLD_FILE)[, .(patient, fold)]
  stopifnot(setequal(published$patient, patient_info$patient))
  patient_info <- merge(patient_info, published, by = "patient")
} else {
  set.seed(SEED)
  patient_info[, random_order := sample.int(.N), by = stratum]
  setorder(patient_info, stratum, random_order)
  # Randomize the starting fold within each (often small) stratum. Resetting every
  # stratum at fold 1 would badly imbalance the folds when many strata have <5
  # patients.
  patient_info[, fold := {
    start <- sample.int(N_FOLDS, 1L)
    ((start - 1L + seq_len(.N) - 1L) %% N_FOLDS) + 1L
  }, by = stratum]
}
setorder(patient_info, patient)
fwrite(patient_info[, .(patient, fold, subtype, panel, has_mid, has_post)],
       file.path(OUT_DIR, "crossfit_patient_folds.tsv"), sep = "\t")

fit_weights <- function(train_meta) {
  train_meta <- copy(train_meta)
  train_meta[, timepoint := droplevels(factor(timepoint, levels = PRIMARY_TP))]
  train_meta[, subtype := droplevels(factor(subtype, levels = MB_SUBTYPES))]
  train_meta[, panel := droplevels(factor(panel))]
  train_meta[, patient := factor(patient)]
  X <- clr[train_meta$sample, , drop = FALSE]
  rows <- vector("list", ncol(X))
  for (j in seq_len(ncol(X))) {
    d <- copy(train_meta)
    d[, y := X[, j]]
    fit <- tryCatch(
      suppressMessages(suppressWarnings(lmerTest::lmer(
        y ~ timepoint + FRAC + TOTAL_COV + subtype + (1 | patient),
        data = d, REML = FALSE,
        control = lmerControl(check.conv.singular = "ignore")
      ))),
      error = function(e) NULL
    )
    if (is.null(fit)) next
    cf <- coef(summary(fit))
    get_term <- function(term, field) {
      if (term %in% rownames(cf)) unname(cf[term, field]) else NA_real_
    }
    rows[[j]] <- data.table(
      motif = colnames(X)[j],
      chemo_weight = get_term("timepointmid-chemo", "Estimate"),
      chemo_p = get_term("timepointmid-chemo", "Pr(>|t|)"),
      postrt_weight = get_term("timepointpost-rt", "Estimate"),
      postrt_p = get_term("timepointpost-rt", "Pr(>|t|)")
    )
  }
  w <- rbindlist(rows, fill = TRUE)
  w[, chemo_q := p.adjust(chemo_p, "BH")]
  w[, postrt_q := p.adjust(postrt_p, "BH")]
  w
}

score_with_weights <- function(samples, weights, contrast, train_meta) {
  weight_col <- paste0(contrast, "_weight")
  w <- weights[[weight_col]]
  names(w) <- weights$motif
  w <- w[colnames(clr)]
  w[!is.finite(w)] <- 0
  denom <- sqrt(sum(w^2))
  if (!is.finite(denom) || denom == 0) stop("Degenerate weight vector")
  w <- w / denom
  raw_all <- as.numeric(clr[samples, , drop = FALSE] %*% w)

  # Fold-specific calibration learned from training baselines only.
  base_samples <- train_meta[timepoint == "baseline", sample]
  raw_base <- as.numeric(clr[base_samples, , drop = FALSE] %*% w)
  center <- mean(raw_base)
  scale <- sd(raw_base)
  if (!is.finite(scale) || scale == 0) scale <- 1
  (raw_all - center) / scale
}

oof_rows <- list()
weight_rows <- list()
for (fold_id in seq_len(N_FOLDS)) {
  test_patients <- patient_info[fold == fold_id, patient]
  train_meta <- primary[!patient %in% test_patients]
  test_meta <- all_mb[patient %in% test_patients]
  cat(sprintf("Fold %d: train=%d samples/%d patients; test=%d samples/%d patients\n",
              fold_id, nrow(train_meta), uniqueN(train_meta$patient),
              nrow(test_meta), uniqueN(test_meta$patient)))

  weights <- fit_weights(train_meta)
  weights[, fold := fold_id]
  weight_rows[[fold_id]] <- weights

  pred <- copy(test_meta)
  pred[, fold := fold_id]
  pred[, chemo_score := score_with_weights(sample, weights, "chemo", train_meta)]
  pred[, postrt_score := score_with_weights(sample, weights, "postrt", train_meta)]
  oof_rows[[fold_id]] <- pred
}

oof <- rbindlist(oof_rows, use.names = TRUE, fill = TRUE)
# panel is already carried through via all_mb; no additional merge required.
setorder(oof, patient, sample)
fwrite(oof, file.path(OUT_DIR, "crossfit_global_motif_scores.tsv"), sep = "\t")
fwrite(rbindlist(weight_rows),
       file.path(OUT_DIR, "crossfit_global_motif_weights.tsv"), sep = "\t")

wilson_ci <- function(x, n, z = qnorm(0.975)) {
  p <- x / n
  den <- 1 + z^2 / n
  center <- (p + z^2 / (2 * n)) / den
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / den
  c(center - half, center + half)
}

auc_probability <- function(d, score_col, treatment_tp) {
  tr <- d[timepoint == treatment_tp, get(score_col)]
  ba <- d[timepoint == "baseline", get(score_col)]
  if (!length(tr) || !length(ba)) return(NA_real_)
  cmp <- outer(tr, ba, "-")
  mean(cmp > 0) + 0.5 * mean(cmp == 0)
}

cluster_boot_auc <- function(d, score_col, treatment_tp, n_boot = N_BOOT) {
  patients <- unique(d$patient)
  vals <- numeric(n_boot)
  set.seed(SEED + match(treatment_tp, PRIMARY_TP))
  for (b in seq_len(n_boot)) {
    draw <- sample(patients, length(patients), replace = TRUE)
    boot <- rbindlist(lapply(seq_along(draw), function(i) {
      z <- copy(d[patient == draw[i]])
      z[, boot_patient := i]
      z
    }))
    vals[b] <- auc_probability(boot, score_col, treatment_tp)
  }
  quantile(vals, c(0.025, 0.975), na.rm = TRUE, names = FALSE)
}

metric_rows <- list()
contrasts <- list(
  list(tp = "mid-chemo", score = "chemo_score", label = "Baseline vs Mid-chemo"),
  list(tp = "post-rt", score = "postrt_score", label = "Baseline vs Post-RT")
)

for (ct in contrasts) {
  d <- oof[timepoint %in% c("baseline", ct$tp)]
  paired <- d[, .(
    delta = mean(get(ct$score)[timepoint == ct$tp]) -
            mean(get(ct$score)[timepoint == "baseline"])
  ), by = patient][is.finite(delta)]
  n_pos <- paired[delta > 0, .N]
  n_neg <- paired[delta < 0, .N]
  ci <- wilson_ci(n_pos, n_pos + n_neg)
  sign_p <- binom.test(n_pos, n_pos + n_neg, 0.5)$p.value
  w_p <- wilcox.test(paired$delta, mu = 0, exact = FALSE)$p.value
  metric_rows[[length(metric_rows) + 1L]] <- data.table(
    analysis = "heldout_paired_concordance", contrast = ct$label,
    score = ct$score, statistic = n_pos / (n_pos + n_neg),
    ci_lo = ci[1], ci_hi = ci[2], n_patients = nrow(paired),
    n_pos, n_neg, p = sign_p, secondary_p = w_p,
    note = "Patient-held-out predictions; Wilson CI; two-sided sign and Wilcoxon tests"
  )

  auc <- auc_probability(d, ct$score, ct$tp)
  auc_ci <- cluster_boot_auc(d, ct$score, ct$tp)
  metric_rows[[length(metric_rows) + 1L]] <- data.table(
    analysis = "heldout_cross_sectional_AUC", contrast = ct$label,
    score = ct$score, statistic = auc,
    ci_lo = auc_ci[1], ci_hi = auc_ci[2], n_patients = uniqueN(d$patient),
    n_pos = d[timepoint == ct$tp, .N], n_neg = d[timepoint == "baseline", .N],
    p = NA_real_, secondary_p = NA_real_,
    note = "P(score_treatment > score_baseline); patient-cluster bootstrap CI"
  )
}

metrics <- rbindlist(metric_rows, fill = TRUE)
fwrite(metrics, file.path(OUT_DIR, "crossfit_global_motif_metrics.tsv"), sep = "\t")
cat("\nPatient-held-out metrics:\n")
print(metrics)
