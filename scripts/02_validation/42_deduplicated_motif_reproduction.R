#!/usr/bin/env Rscript
# Reproduce the primary patient-held-out treatment-signature analysis using
# coordinate-deduplicated global 5' motif counts.

suppressPackageStartupMessages({
  library(data.table)
  library(lme4)
  library(lmerTest)
})

OUT_DIR <- "data"
COMPACT <- "data/compact_break_motifs.tsv.gz"
N_FOLDS <- 5L
N_BOOT <- 500L
SEED <- 20260725L
MB <- c("SHH", "G3", "G4", "WNT")
PRIMARY_TP <- c("baseline", "mid-chemo", "post-rt")

meta <- as.data.table(readRDS(file.path(OUT_DIR, "meta.rds")))
historical <- readRDS(file.path(OUT_DIR, "motif5_mat.rds"))
compact <- fread(cmd = sprintf("gzip -dc %s", shQuote(COMPACT)))
folds <- fread(file.path(OUT_DIR, "crossfit_patient_folds.tsv"))
historical_weights <- fread(file.path(OUT_DIR, "crossfit_global_motif_weights.tsv"))
clinical <- fread(file.path(OUT_DIR, "clinical_sample_map.tsv"))
sample_panel <- unique(clinical[, .(sample, panel)])

make_matrix <- function(value_col) {
  w <- dcast(compact, sample ~ motif_5p, value.var = value_col, fill = 0)
  ans <- as.matrix(w[, -1])
  rownames(ans) <- w$sample
  storage.mode(ans) <- "double"
  ans
}

raw_counts <- make_matrix("count_raw")
dedup_counts <- make_matrix("count_deduplicated")
motifs <- Reduce(intersect, list(colnames(historical), colnames(raw_counts), colnames(dedup_counts)))
samples <- Reduce(intersect, list(rownames(historical), rownames(raw_counts), rownames(dedup_counts)))
historical <- historical[samples, motifs, drop = FALSE]
raw_counts <- raw_counts[samples, motifs, drop = FALSE]
dedup_counts <- dedup_counts[samples, motifs, drop = FALSE]

to_clr <- function(x) {
  freq <- x / rowSums(x)
  lx <- log(freq + 1e-8)
  lx - rowMeans(lx)
}
hist_clr <- to_clr(historical)
raw_clr <- to_clr(raw_counts)
dedup_clr <- to_clr(dedup_counts)

sample_cor <- data.table(
  sample = samples,
  cor_historical_new_raw = vapply(samples, function(s)
    cor(hist_clr[s, ], raw_clr[s, ]), numeric(1)),
  cor_new_raw_deduplicated = vapply(samples, function(s)
    cor(raw_clr[s, ], dedup_clr[s, ]), numeric(1)),
  cor_historical_deduplicated = vapply(samples, function(s)
    cor(hist_clr[s, ], dedup_clr[s, ]), numeric(1))
)
dup <- compact[, .(raw = sum(count_raw), dedup = sum(count_deduplicated)), by = sample]
dup[, coordinate_duplicate_fraction := 1 - dedup / raw]
sample_cor <- merge(sample_cor, dup, by = "sample")
fwrite(sample_cor, file.path(OUT_DIR, "dedup_motif_pipeline_correlations.tsv"), sep = "\t")

primary <- meta[
  sample %in% samples & subtype %chin% MB & timepoint %chin% PRIMARY_TP &
    !is.na(patient) & is.finite(FRAC) & is.finite(TOTAL_COV)
]
primary <- merge(primary, sample_panel, by = "sample", all.x = TRUE)
primary[is.na(panel), panel := "unknown"]
primary <- merge(primary, folds[, .(patient, fold)], by = "patient", all.x = TRUE)
primary[, `:=`(
  timepoint = factor(timepoint, levels = PRIMARY_TP),
  subtype = factor(subtype, levels = MB),
# NOTE: `panel` is eventual clinical outcome (B=relapsed, C=no progression), not a sequencing
# panel. It is carried through for the outcome analysis (script 49) but, since 2026-10-01, is
# not a covariate in weight learning.
  panel = factor(panel),
  patient = factor(patient)
)]
if (anyNA(primary$fold)) stop("Missing original patient fold assignments")

fit_weights <- function(train_meta, X) {
  rows <- vector("list", ncol(X))
  for (j in seq_len(ncol(X))) {
    z <- copy(train_meta)
    z[, y := X[sample, j]]
    fit <- tryCatch(suppressMessages(suppressWarnings(lmerTest::lmer(
      y ~ timepoint + FRAC + TOTAL_COV + subtype + (1 | patient),
      data = z, REML = FALSE,
      control = lmerControl(check.conv.singular = "ignore")
    ))), error = function(e) NULL)
    if (is.null(fit)) next
    cf <- coef(summary(fit))
    val <- function(term, field)
      if (term %in% rownames(cf)) unname(cf[term, field]) else NA_real_
    rows[[j]] <- data.table(
      motif = colnames(X)[j],
      chemo_weight = val("timepointmid-chemo", "Estimate"),
      postrt_weight = val("timepointpost-rt", "Estimate")
    )
  }
  rbindlist(rows, fill = TRUE)
}

score_samples <- function(sample_ids, weights, contrast, train_meta, X) {
  w <- weights[[paste0(contrast, "_weight")]]
  names(w) <- weights$motif
  w <- w[colnames(X)]
  w[!is.finite(w)] <- 0
  w <- w / sqrt(sum(w^2))
  base <- train_meta[timepoint == "baseline", sample]
  raw_base <- as.numeric(X[base, , drop = FALSE] %*% w)
  center <- mean(raw_base)
  scale <- sd(raw_base)
  if (!is.finite(scale) || scale == 0) scale <- 1
  (as.numeric(X[sample_ids, , drop = FALSE] %*% w) - center) / scale
}

run_crossfit <- function(mode = c("retrained_dedup", "locked_historical")) {
  mode <- match.arg(mode)
  rows <- list()
  weights_out <- list()
  for (f in seq_len(N_FOLDS)) {
    train <- primary[fold != f]
    test <- primary[fold == f]
    if (mode == "retrained_dedup") {
      w <- fit_weights(train, dedup_clr)
    } else {
      w <- historical_weights[fold == f, .(motif, chemo_weight, postrt_weight)]
    }
    w[, fold := f]
    weights_out[[f]] <- w
    z <- copy(test)
    z[, chemo_score := score_samples(sample, w, "chemo", train, dedup_clr)]
    z[, postrt_score := score_samples(sample, w, "postrt", train, dedup_clr)]
    rows[[f]] <- z
  }
  list(scores = rbindlist(rows), weights = rbindlist(weights_out))
}

auc_probability <- function(d, score, tp) {
  tr <- d[timepoint == tp, get(score)]
  ba <- d[timepoint == "baseline", get(score)]
  cmp <- outer(tr, ba, "-")
  mean(cmp > 0) + 0.5 * mean(cmp == 0)
}

bootstrap_auc <- function(d, score, tp) {
  patients <- unique(d$patient)
  set.seed(SEED + match(tp, PRIMARY_TP))
  vals <- replicate(N_BOOT, {
    draw <- sample(patients, length(patients), TRUE)
    b <- rbindlist(lapply(seq_along(draw), function(i) d[patient == draw[i]]))
    auc_probability(b, score, tp)
  })
  unname(quantile(vals, c(.025, .975), na.rm = TRUE))
}

summarize_scores <- function(scores, mode) {
  specs <- list(
    list(tp = "mid-chemo", score = "chemo_score"),
    list(tp = "post-rt", score = "postrt_score"),
    list(tp = "post-rt", score = "chemo_score")   # locked vector, as in the primary analysis
  )
  rbindlist(lapply(specs, function(s) {
    d <- scores[timepoint %chin% c("baseline", s$tp)]
    paired <- d[, .(
      delta = mean(get(s$score)[timepoint == s$tp]) -
        mean(get(s$score)[timepoint == "baseline"])
    ), by = patient][is.finite(delta)]
    n_up <- paired[delta > 0, .N]
    n_down <- paired[delta < 0, .N]
    auc <- auc_probability(d, s$score, s$tp)
    ci <- bootstrap_auc(d, s$score, s$tp)
    data.table(
      mode, contrast = paste(s$tp, "vs baseline"), score = s$score,
      n_paired = nrow(paired), n_up, n_down,
      concordance = n_up / (n_up + n_down),
      median_delta = median(paired$delta),
      sign_p = binom.test(n_up, n_up + n_down, .5)$p.value,
      wilcoxon_p = wilcox.test(paired$delta, exact = FALSE)$p.value,
      auc, auc_ci_low = ci[1], auc_ci_high = ci[2]
    )
  }))
}

retrained <- run_crossfit("retrained_dedup")
locked <- run_crossfit("locked_historical")
metrics <- rbind(
  summarize_scores(retrained$scores, "deduplicated_retrained"),
  summarize_scores(locked$scores, "deduplicated_original_locked_weights")
)

fwrite(retrained$scores, file.path(OUT_DIR, "dedup_crossfit_scores_retrained.tsv"), sep = "\t")
fwrite(retrained$weights, file.path(OUT_DIR, "dedup_crossfit_weights_retrained.tsv"), sep = "\t")
fwrite(locked$scores, file.path(OUT_DIR, "dedup_crossfit_scores_locked.tsv"), sep = "\t")
fwrite(metrics, file.path(OUT_DIR, "dedup_crossfit_reproduction_metrics.tsv"), sep = "\t")

cat("\nPipeline correlations:\n")
print(sample_cor[, lapply(.SD, function(x) c(
  min = min(x), q1 = quantile(x, .25), median = median(x),
  mean = mean(x), q3 = quantile(x, .75), max = max(x)
)), .SDcols = patterns("^cor_")])
cat("\nDeduplicated patient-held-out reproduction:\n")
print(metrics)
