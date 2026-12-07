#!/usr/bin/env Rscript
# 52_locked_score_metrics.R
#
# Headline metrics for the single locked score: the patient-held-out mid-chemotherapy
# weight vector (chemo_score from 21_crossfit_global_motif.R) applied to both
# on-treatment contrasts. Reproduces data/crossfit_locked_chemo_score_metrics.tsv,
# which previously had no committed producer. Paired statistics and the
# patient-cluster bootstrap follow 21_crossfit_global_motif.R exactly (same seed rule,
# same number of resamples), so the AUC intervals match.
#
# Run from the repository root.
# Input:  data/crossfit_global_motif_scores.tsv
# Output: data/crossfit_locked_chemo_score_metrics.tsv

suppressPackageStartupMessages(library(data.table))

OUT_DIR <- "data"
N_BOOT <- 1000L
SEED <- 20260713L
PRIMARY_TP <- c("baseline", "mid-chemo", "post-rt")

oof <- fread(file.path(OUT_DIR, "crossfit_global_motif_scores.tsv"))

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
  cmp <- outer(tr, ba, "-")
  mean(cmp > 0) + 0.5 * mean(cmp == 0)
}

cluster_boot_auc <- function(d, score_col, treatment_tp) {
  patients <- unique(d$patient)
  vals <- numeric(N_BOOT)
  set.seed(SEED + match(treatment_tp, PRIMARY_TP))
  for (b in seq_len(N_BOOT)) {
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

rows <- lapply(c("mid-chemo", "post-rt"), function(tp) {
  d <- oof[timepoint %in% c("baseline", tp)]
  paired <- d[, .(delta = mean(chemo_score[timepoint == tp]) -
                          mean(chemo_score[timepoint == "baseline"])),
              by = patient][is.finite(delta)]
  n_pos <- paired[delta > 0, .N]; n_neg <- paired[delta < 0, .N]
  ci <- wilson_ci(n_pos, n_pos + n_neg)
  auc_ci <- cluster_boot_auc(d, "chemo_score", tp)
  data.table(
    contrast = if (tp == "mid-chemo") "Baseline vs Mid-chemo" else "Baseline vs Post-RT",
    score = "chemo_score", n_paired = nrow(paired), n_pos, n_neg,
    concordance = n_pos / (n_pos + n_neg), conc_lo = ci[1], conc_hi = ci[2],
    median_delta = median(paired$delta),
    sign_p = binom.test(n_pos, n_pos + n_neg, 0.5)$p.value,
    wilcox_p = wilcox.test(paired$delta, mu = 0, exact = FALSE)$p.value,
    auc = auc_probability(d, "chemo_score", tp), auc_lo = auc_ci[1], auc_hi = auc_ci[2],
    n_treat = d[timepoint == tp, .N], n_base = d[timepoint == "baseline", .N])
})
metrics <- rbindlist(rows)
fwrite(metrics, file.path(OUT_DIR, "crossfit_locked_chemo_score_metrics.tsv"), sep = "\t")
print(metrics)
