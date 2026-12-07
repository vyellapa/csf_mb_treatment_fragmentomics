#!/usr/bin/env Rscript
# Outcome-group transfer: learn all motif weights and calibration in one clinical
# outcome group, then apply them without refitting to the other. Because the
# groups are defined by eventual relapse, transfer in BOTH directions shows the
# therapy signature does not depend on whether the patient ultimately relapsed --
# biological evidence for a treatment-exposure (pharmacodynamic) readout, not a
# technical batch check.
#
# NOTE ON `panel`: this is NOT a sequencing panel. Every library in this study
# was low-pass whole-genome sequenced with the same protocol. `panel` is the
# manuscript FIGURE-panel label in reviewed.csv and encodes eventual clinical
# outcome exactly: B = relapsed, C = no progression (identical to
# clinical_ground_truth; verified 192/0 and 0/282). It is patient-level.

suppressPackageStartupMessages({
  library(data.table)
  library(lme4)
  library(lmerTest)
})

OUT_DIR <- "data"
PRIMARY_TP <- c("baseline", "mid-chemo", "post-rt")
MB_SUBTYPES <- c("SHH", "G3", "G4", "WNT")

meta <- as.data.table(readRDS(file.path(OUT_DIR, "meta.rds")))
m5 <- readRDS(file.path(OUT_DIR, "motif5_mat.rds"))
clinical <- fread(file.path(OUT_DIR, "clinical_sample_map.tsv"))
panel_map <- unique(clinical[, .(sample, panel)])

freq <- m5 / rowSums(m5)
lf <- log(freq + 1e-8)
clr <- lf - rowMeans(lf)

d <- merge(meta, panel_map, by = "sample", all.x = TRUE)
d <- d[subtype %in% MB_SUBTYPES & timepoint %in% PRIMARY_TP &
       panel %in% c("B", "C") & sample %in% rownames(clr) &
       complete.cases(patient, FRAC, TOTAL_COV)]
d[, timepoint := factor(timepoint, levels = PRIMARY_TP)]
d[, subtype := factor(subtype, levels = MB_SUBTYPES)]

fit_weights <- function(train) {
  z0 <- copy(train)
  z0[, timepoint := droplevels(factor(timepoint, levels = PRIMARY_TP))]
  z0[, subtype := droplevels(factor(subtype, levels = MB_SUBTYPES))]
  z0[, patient := factor(patient)]
  X <- clr[z0$sample, , drop = FALSE]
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
    val <- function(term, field) if (term %in% rownames(cf)) unname(cf[term, field]) else NA_real_
    rows[[j]] <- data.table(
      motif = colnames(X)[j],
      chemo_weight = val("timepointmid-chemo", "Estimate"),
      postrt_weight = val("timepointpost-rt", "Estimate"))
  }
  rbindlist(rows, fill = TRUE)
}

score_target <- function(target, train, weights, contrast) {
  wc <- paste0(contrast, "_weight")
  w <- weights[[wc]]; names(w) <- weights$motif
  w <- w[colnames(clr)]; w[!is.finite(w)] <- 0
  w <- w / sqrt(sum(w^2))
  raw <- as.numeric(clr[target$sample, , drop = FALSE] %*% w)
  base <- train[timepoint == "baseline", sample]
  raw_base <- as.numeric(clr[base, , drop = FALSE] %*% w)
  sc <- sd(raw_base); if (!is.finite(sc) || sc == 0) sc <- 1
  (raw - mean(raw_base)) / sc
}

score_rows <- list(); weight_rows <- list()
for (source_panel in c("B", "C")) {
  target_panel <- setdiff(c("B", "C"), source_panel)
  train <- d[panel == source_panel]
  test <- copy(d[panel == target_panel])
  weights <- fit_weights(train)
  weights[, `:=`(source_panel = source_panel, target_panel = target_panel)]
  weight_rows[[source_panel]] <- weights
  test[, `:=`(
    source_panel = source_panel,
    target_panel = target_panel,
    chemo_score = score_target(test, train, weights, "chemo"),
    postrt_score = score_target(test, train, weights, "postrt"))]
  score_rows[[source_panel]] <- test
}

scores <- rbindlist(score_rows)
weights <- rbindlist(weight_rows)
fwrite(scores, file.path(OUT_DIR, "leave_one_panel_out_scores.tsv"), sep = "\t")
fwrite(weights, file.path(OUT_DIR, "leave_one_panel_out_weights.tsv"), sep = "\t")

auc_prob <- function(tr, ba) {
  cmp <- outer(tr, ba, "-")
  mean(cmp > 0) + .5 * mean(cmp == 0)
}

rows <- list()
for (src in c("B", "C")) {
  for (spec in list(list(tp="mid-chemo", score="chemo_score"),
                    list(tp="post-rt", score="postrt_score"),
                    list(tp="post-rt", score="chemo_score"))) {
    z <- scores[source_panel == src & timepoint %in% c("baseline", spec$tp)]
    paired <- z[, .(delta = mean(get(spec$score)[timepoint == spec$tp]) -
                             mean(get(spec$score)[timepoint == "baseline"])),
                by = patient][is.finite(delta)]
    up <- sum(paired$delta > 0); down <- sum(paired$delta < 0)
    rows[[length(rows) + 1L]] <- data.table(
      source_panel = src, target_panel = unique(z$target_panel), contrast = spec$tp, score = spec$score,
      n_train_patients = uniqueN(d[panel == src, patient]),
      n_target_patients = uniqueN(z$patient), n_paired = nrow(paired),
      n_up = up, n_down = down, concordance = up / (up + down),
      median_delta = median(paired$delta),
      sign_p = binom.test(up, up + down, .5)$p.value,
      auc = auc_prob(z[timepoint == spec$tp, get(spec$score)],
                     z[timepoint == "baseline", get(spec$score)]))
  }
}
metrics <- rbindlist(rows)
fwrite(metrics, file.path(OUT_DIR, "leave_one_panel_out_metrics.tsv"), sep = "\t")
print(metrics)
