#!/usr/bin/env Rscript
# 55_nonmb_rescore.R
#
# External check in other CNS embryonal tumours treated on the same trial (SJMB03:
# pineoblastoma, ATRT, ETMR; Liu et al. 2021). None of these libraries enters any
# model in the medulloblastoma analysis, so they are held out by construction.
#
# The final motif weights are learned once on every medulloblastoma primary-timepoint
# library with the model used in 21_crossfit_global_motif.R (timepoint, tumour fraction,
# coverage, subgroup, outcome group, patient random intercept) and calibrated on every
# medulloblastoma baseline. The mid-chemotherapy weight vector (the locked score) is
# applied to every non-medulloblastoma library, and each follow-up sample is compared
# with that patient's own baseline.
#
# Run from the repository root.
# Inputs:  data/meta.rds, data/motif5_mat.rds, data/clinical_sample_map.tsv
# Outputs: data/final_all_mb_motif_weights.tsv
#          data/nonmb_locked_scores.tsv
#          data/nonmb_locked_paired.tsv

suppressPackageStartupMessages({
  library(data.table)
  library(lme4)
  library(lmerTest)
})

OUT_DIR <- "data"
MB_SUBTYPES <- c("SHH", "G3", "G4", "WNT")
PRIMARY_TP <- c("baseline", "mid-chemo", "post-rt")
TP_ORDER <- c("post-rt", "mid-chemo", "end-tx", "3m off", "6m off", "9m off",
              "12m off", "15m off", "18m off", "21m off", "27m off")

meta <- as.data.table(readRDS(file.path(OUT_DIR, "meta.rds")))
m5 <- readRDS(file.path(OUT_DIR, "motif5_mat.rds"))
clinical <- fread(file.path(OUT_DIR, "clinical_sample_map.tsv"))

freq <- m5 / rowSums(m5)
log_freq <- log(freq + 1e-8)
clr <- log_freq - rowMeans(log_freq)

train <- meta[subtype %in% MB_SUBTYPES & timepoint %in% PRIMARY_TP & !is.na(patient) &
              !is.na(FRAC) & !is.na(TOTAL_COV) & sample %in% rownames(clr)]
train <- merge(train, unique(clinical[, .(sample, panel)]), by = "sample", all.x = TRUE)
train[is.na(panel), panel := "unknown"]
train[, `:=`(timepoint = factor(timepoint, levels = PRIMARY_TP),
             subtype = factor(subtype, levels = MB_SUBTYPES),
             panel = factor(panel), patient = factor(patient))]
cat(sprintf("Training: %d medulloblastoma libraries, %d patients\n",
            nrow(train), uniqueN(train$patient)))

X <- clr[train$sample, , drop = FALSE]
w <- rbindlist(lapply(seq_len(ncol(X)), function(j) {
  z <- copy(train); z[, y := X[, j]]
  fit <- suppressMessages(suppressWarnings(lmerTest::lmer(
    y ~ timepoint + FRAC + TOTAL_COV + subtype + (1 | patient),
    data = z, REML = FALSE, control = lmerControl(check.conv.singular = "ignore"))))
  cf <- coef(summary(fit))
  data.table(motif = colnames(X)[j],
             chemo_weight = cf["timepointmid-chemo", "Estimate"],
             postrt_weight = cf["timepointpost-rt", "Estimate"])
}))
fwrite(w, file.path(OUT_DIR, "final_all_mb_motif_weights.tsv"), sep = "\t")

v <- w$chemo_weight; names(v) <- w$motif; v <- v[colnames(clr)]; v <- v / sqrt(sum(v^2))
raw_base <- as.numeric(clr[train[timepoint == "baseline", sample], , drop = FALSE] %*% v)

nonmb <- meta[!is.na(subtype) & !subtype %in% MB_SUBTYPES & !is.na(patient) &
              sample %in% rownames(clr)]
nonmb[, chemo_score := (as.numeric(clr[sample, , drop = FALSE] %*% v) - mean(raw_base)) /
                         sd(raw_base)]
fwrite(nonmb[, .(sample, patient, subtype, timepoint, FRAC, TOTAL_COV, chemo_score)],
       file.path(OUT_DIR, "nonmb_locked_scores.tsv"), sep = "\t")

base <- nonmb[timepoint == "baseline", .(patient, b_score = chemo_score, b_FRAC = FRAC)]
fu <- merge(nonmb[timepoint != "baseline" & !is.na(timepoint)], base, by = "patient")
fu[, delta := chemo_score - b_score]

summ <- function(z, label) {
  per_pat <- z[, .(delta = median(delta)), by = patient]
  k <- sum(per_pat$delta > 0); n <- nrow(per_pat)
  data.table(set = label, n_samples = nrow(z), n_patients = n, n_patients_up = k,
             concordance = if (n) k / n else NA_real_,
             sign_p = if (n) binom.test(k, n)$p.value else NA_real_,
             median_delta = if (n) median(per_pat$delta) else NA_real_,
             subtypes = paste(sort(unique(z$subtype)), collapse = "; "))
}
out <- rbind(
  summ(fu[timepoint == "post-rt"], "post-rt"),
  summ(fu[timepoint == "mid-chemo"], "mid-chemo"),
  summ(fu[timepoint %in% c("post-rt", "mid-chemo")], "either on-treatment window (patient median)"),
  summ(fu, "all post-baseline samples (patient median)"))
fwrite(out, file.path(OUT_DIR, "nonmb_locked_paired.tsv"), sep = "\t")
cat(sprintf("Non-medulloblastoma: %d libraries, %d patients (%d with a baseline)\n",
            nrow(nonmb), uniqueN(nonmb$patient), nrow(base)))
print(out)
