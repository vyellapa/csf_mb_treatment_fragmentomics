#!/usr/bin/env Rscript
# Patient-held-out motif analysis within prespecified fragment-length bins.
# Motif weights are relearned inside each training fold and length bin, so a
# treatment effect cannot be produced merely by changing the abundance of
# short versus long fragments.

suppressPackageStartupMessages({
  library(data.table)
  library(lme4)
  library(lmerTest)
})

OUT_DIR <- "data"
MB_SUBTYPES <- c("SHH", "G3", "G4", "WNT")
PRIMARY_TP <- c("baseline", "mid-chemo", "post-rt")
MIN_BIN_FRAGMENTS <- 100000L

counts <- fread(file.path(OUT_DIR, "length_binned_motif_counts.tsv.gz"))
meta <- as.data.table(readRDS(file.path(OUT_DIR, "meta.rds")))
clinical <- fread(file.path(OUT_DIR, "clinical_sample_map.tsv"))
folds <- fread(file.path(OUT_DIR, "crossfit_patient_folds.tsv"))[, .(patient, fold)]
motif_cols <- grep("^[ACGT]{4}$", names(counts), value = TRUE)

if (length(motif_cols) != 256L) stop("Expected 256 motif columns")
counts <- counts[n_fragments >= MIN_BIN_FRAGMENTS]
Xraw <- as.matrix(counts[, ..motif_cols])
freq <- Xraw / rowSums(Xraw)
log_freq <- log(freq + 1e-8)
Xclr <- log_freq - rowMeans(log_freq)
rownames(Xclr) <- paste(counts$sample, counts$length_bin, sep = "|")

d <- merge(meta, counts[, .(sample, length_bin, n_fragments)], by = "sample")
d <- merge(d, unique(clinical[, .(sample, panel)]), by = "sample", all.x = TRUE)
d <- merge(d, folds, by = "patient", all.x = TRUE)
d[is.na(panel), panel := "unknown"]
d <- d[subtype %in% MB_SUBTYPES & timepoint %in% PRIMARY_TP &
       complete.cases(FRAC, TOTAL_COV, patient, fold)]
d[, row_id := paste(sample, length_bin, sep = "|")]

fit_weights <- function(train, bin) {
  z0 <- copy(train[length_bin == bin])
  z0[, timepoint := droplevels(factor(timepoint, levels = PRIMARY_TP))]
  z0[, subtype := droplevels(factor(subtype, levels = MB_SUBTYPES))]
# NOTE: `panel` is eventual clinical outcome (B=relapsed, C=no progression), not a sequencing
# panel. It is carried through for the outcome analysis (script 49) but, since 2026-10-01, is
# not a covariate in weight learning.
  z0[, panel := droplevels(factor(panel))]
  z0[, patient := factor(patient)]
  X <- Xclr[z0$row_id, , drop = FALSE]
  rows <- vector("list", ncol(X))
  for (j in seq_len(ncol(X))) {
    z <- copy(z0); z[, y := X[, j]]
    fit <- tryCatch(suppressMessages(suppressWarnings(lmerTest::lmer(
      y ~ timepoint + FRAC + TOTAL_COV + subtype + (1 | patient),
      data = z, REML = FALSE,
      control = lmerControl(check.conv.singular = "ignore")))),
      error = function(e) NULL)
    if (is.null(fit)) next
    cf <- coef(summary(fit))
    get_est <- function(term) if (term %in% rownames(cf)) unname(cf[term, "Estimate"]) else NA_real_
    rows[[j]] <- data.table(motif = colnames(X)[j],
                            chemo_weight = get_est("timepointmid-chemo"),
                            postrt_weight = get_est("timepointpost-rt"))
  }
  rbindlist(rows, fill = TRUE)
}

score_rows <- list(); weight_rows <- list(); oi <- 0L
for (bin in sort(unique(d$length_bin))) {
  for (fold_id in sort(unique(d$fold))) {
    train <- d[fold != fold_id]
    test <- d[fold == fold_id & length_bin == bin]
    if (!nrow(test)) next
    wdt <- fit_weights(train, bin)
    wdt[, `:=`(length_bin = bin, fold = fold_id)]
    weight_rows[[length(weight_rows) + 1L]] <- wdt
    pred <- copy(test)
    for (contrast in c("chemo", "postrt")) {
      w <- wdt[[paste0(contrast, "_weight")]]
      names(w) <- wdt$motif; w <- w[colnames(Xclr)]; w[!is.finite(w)] <- 0
      w <- w / sqrt(sum(w^2))
      raw <- as.numeric(Xclr[pred$row_id, , drop = FALSE] %*% w)
      train_bin <- train[length_bin == bin]
      base_ids <- train_bin[timepoint == "baseline", row_id]
      raw_base <- as.numeric(Xclr[base_ids, , drop = FALSE] %*% w)
      sc <- sd(raw_base); if (!is.finite(sc) || sc == 0) sc <- 1
      pred[, (paste0(contrast, "_score")) := (raw - mean(raw_base)) / sc]
    }
    oi <- oi + 1L; score_rows[[oi]] <- pred
  }
}

scores <- rbindlist(score_rows, fill = TRUE)
weights <- rbindlist(weight_rows, fill = TRUE)
fwrite(scores, file.path(OUT_DIR, "length_controlled_motif_scores.tsv"), sep = "\t")
fwrite(weights, file.path(OUT_DIR, "length_controlled_motif_weights.tsv"), sep = "\t")

rows <- list()
for (bin in sort(unique(scores$length_bin))) {
  for (spec in list(list(tp="mid-chemo", score="chemo_score"),
                    list(tp="post-rt", score="postrt_score"),
                    list(tp="post-rt", score="chemo_score"))) {
    z <- scores[length_bin == bin & timepoint %in% c("baseline", spec$tp)]
    paired <- z[, .(delta = mean(get(spec$score)[timepoint == spec$tp]) -
                             mean(get(spec$score)[timepoint == "baseline"])),
                by = patient][is.finite(delta)]
    up <- sum(paired$delta > 0); down <- sum(paired$delta < 0)
    rows[[length(rows) + 1L]] <- data.table(
      length_bin = bin, contrast = spec$tp, score = spec$score, n_patients = nrow(paired),
      n_up = up, n_down = down, concordance = up / (up + down),
      median_delta = median(paired$delta),
      sign_p = binom.test(up, up + down, 0.5)$p.value,
      wilcoxon_p = wilcox.test(paired$delta, exact = FALSE)$p.value)
  }
}
metrics <- rbindlist(rows)
metrics[, q := p.adjust(sign_p, "BH")]
fwrite(metrics, file.path(OUT_DIR, "length_controlled_motif_metrics.tsv"), sep = "\t")
print(metrics)
