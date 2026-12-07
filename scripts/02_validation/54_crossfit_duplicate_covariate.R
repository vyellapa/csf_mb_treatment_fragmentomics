#!/usr/bin/env Rscript
# 54_crossfit_duplicate_covariate.R
#
# Sensitivity analysis for library amplification. Repeats the patient-held-out
# cross-fit of 21_crossfit_global_motif.R on the same folds, adding the
# coordinate-duplicate fraction (proxy for PCR amplification / library complexity;
# PCR cycle numbers are unavailable) as a fixed effect in every per-motif mixed model.
# The timepoint coefficients therefore exclude motif variation explained by
# duplication. Scoring and fold-specific calibration are unchanged. The mid-chemotherapy
# weight vector scores both contrasts, as for the primary locked score.
#
# Run from the repository root.
# Inputs:  data/meta.rds, data/motif5_mat.rds, data/clinical_sample_map.tsv,
#          data/crossfit_patient_folds.tsv, data/dedup_motif_pipeline_correlations.tsv
# Outputs: data/crossfit_dupcov_scores.tsv, data/crossfit_dupcov_weights.tsv,
#          data/crossfit_dupcov_metrics.tsv

suppressPackageStartupMessages({
  library(data.table)
  library(lme4)
  library(lmerTest)
})

OUT_DIR <- "data"
N_BOOT <- 1000L
SEED <- 20260713L
MB_SUBTYPES <- c("SHH", "G3", "G4", "WNT")
PRIMARY_TP <- c("baseline", "mid-chemo", "post-rt")

meta <- as.data.table(readRDS(file.path(OUT_DIR, "meta.rds")))
m5 <- readRDS(file.path(OUT_DIR, "motif5_mat.rds"))
clinical <- fread(file.path(OUT_DIR, "clinical_sample_map.tsv"))
folds <- fread(file.path(OUT_DIR, "crossfit_patient_folds.tsv"))[, .(patient, fold)]
dup <- fread(file.path(OUT_DIR, "dedup_motif_pipeline_correlations.tsv"))[
  , .(sample, dup_frac = coordinate_duplicate_fraction)]

freq <- m5 / rowSums(m5)
log_freq <- log(freq + 1e-8)
clr <- log_freq - rowMeans(log_freq)

sample_panel <- unique(clinical[, .(sample, panel)])
prep <- function(x) {
  x <- merge(x, sample_panel, by = "sample", all.x = TRUE)
  x[is.na(panel), panel := "unknown"]
  x <- merge(x, dup, by = "sample", all.x = TRUE)
  merge(x, folds, by = "patient", all.x = TRUE)
}
primary <- prep(meta[subtype %in% MB_SUBTYPES & timepoint %in% PRIMARY_TP &
                     !is.na(patient) & !is.na(FRAC) & !is.na(TOTAL_COV) &
                     sample %in% rownames(clr)])
all_mb <- prep(meta[subtype %in% MB_SUBTYPES & !is.na(patient) & sample %in% rownames(clr)])
if (anyNA(primary$fold) || anyNA(primary$dup_frac)) stop("Missing fold or duplicate fraction")

fit_weights <- function(train) {
  train <- copy(train)
  train[, timepoint := droplevels(factor(timepoint, levels = PRIMARY_TP))]
  train[, subtype := droplevels(factor(subtype, levels = MB_SUBTYPES))]
  train[, panel := droplevels(factor(panel))]
  train[, patient := factor(patient)]
  X <- clr[train$sample, , drop = FALSE]
  rbindlist(lapply(seq_len(ncol(X)), function(j) {
    z <- copy(train); z[, y := X[, j]]
    fit <- tryCatch(suppressMessages(suppressWarnings(lmerTest::lmer(
      y ~ timepoint + FRAC + TOTAL_COV + dup_frac + subtype + (1 | patient),
      data = z, REML = FALSE, control = lmerControl(check.conv.singular = "ignore")))),
      error = function(e) NULL)
    if (is.null(fit)) return(NULL)
    cf <- coef(summary(fit))
    data.table(motif = colnames(X)[j],
               chemo_weight = cf["timepointmid-chemo", "Estimate"],
               postrt_weight = cf["timepointpost-rt", "Estimate"],
               dup_coef = cf["dup_frac", "Estimate"])
  }))
}

score <- function(samples, w, train) {
  v <- w$chemo_weight; names(v) <- w$motif; v <- v[colnames(clr)]; v[!is.finite(v)] <- 0
  v <- v / sqrt(sum(v^2))
  raw_base <- as.numeric(clr[train[timepoint == "baseline", sample], , drop = FALSE] %*% v)
  sc <- sd(raw_base); if (!is.finite(sc) || sc == 0) sc <- 1
  (as.numeric(clr[samples, , drop = FALSE] %*% v) - mean(raw_base)) / sc
}

oof <- list(); wts <- list()
for (f in sort(unique(folds$fold))) {
  train <- primary[fold != f]
  test <- copy(all_mb[fold == f])
  w <- fit_weights(train)
  test[, chemo_score_dupcov := score(sample, w, train)]
  oof[[f]] <- test; wts[[f]] <- w[, fold := f]
  cat(sprintf("fold %d done\n", f))
}
oof <- rbindlist(oof); setorder(oof, patient, sample)
fwrite(oof, file.path(OUT_DIR, "crossfit_dupcov_scores.tsv"), sep = "\t")
fwrite(rbindlist(wts), file.path(OUT_DIR, "crossfit_dupcov_weights.tsv"), sep = "\t")

auc_probability <- function(d, tp) {
  cmp <- outer(d[timepoint == tp, chemo_score_dupcov], d[timepoint == "baseline", chemo_score_dupcov], "-")
  mean(cmp > 0) + 0.5 * mean(cmp == 0)
}
metrics <- rbindlist(lapply(c("post-rt", "mid-chemo"), function(tp) {
  d <- oof[timepoint %in% c("baseline", tp)]
  paired <- d[, .(delta = mean(chemo_score_dupcov[timepoint == tp]) -
                          mean(chemo_score_dupcov[timepoint == "baseline"])),
              by = patient][is.finite(delta)]
  k <- paired[delta > 0, .N]; n <- nrow(paired)
  patients <- unique(d$patient)
  set.seed(SEED + match(tp, PRIMARY_TP))
  boot <- replicate(N_BOOT, {
    draw <- sample(patients, length(patients), replace = TRUE)
    auc_probability(rbindlist(lapply(draw, function(p) d[patient == p])), tp)
  })
  data.table(contrast = tp, score = "chemo_score_dupcov", n_paired = n, n_up = k,
             concordance = k / n, sign_p = binom.test(k, n)$p.value,
             median_delta = median(paired$delta), auc = auc_probability(d, tp),
             auc_lo = quantile(boot, 0.025), auc_hi = quantile(boot, 0.975))
}))
fwrite(metrics, file.path(OUT_DIR, "crossfit_dupcov_metrics.tsv"), sep = "\t")
print(metrics)
