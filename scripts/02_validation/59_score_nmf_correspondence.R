#!/usr/bin/env Rscript
# 59_score_nmf_correspondence.R
#
# What does the locked motif score pick up, in terms of the NMF end-motif profiles?
# Run from the repository root, after 21_crossfit_global_motif.R and 23_nmf_patient_effects.R.
#
# Descriptive only: the score weights and the NMF were both learned from the 254 medulloblastoma
# primary-timepoint libraries, and the NMF is not held out, so agreement is expected.
#   1. Motif level: correlation of the locked weights with each profile's distinctiveness,
#      log(W_kv) minus the mean over profiles of log(W_jv) for motif v, and the profile for which
#      each of the 25 most negative and 25 most positive weights is most distinctive.
#   2. Within patient: correlation of the change in held-out score from baseline with the
#      change in each profile contribution, and R^2 of the score change on all contributions
#      (one dropped, as contributions sum to one).
#
# Inputs:  data/final_all_mb_motif_weights.tsv, data/crossfit_global_motif_weights.tsv,
#          data/crossfit_global_motif_scores.tsv, data/nmf_profiles.tsv, data/nmf_contributions.tsv,
#          data/nmf_profile_labels.tsv
#          data/nmf_high_background_patients.tsv
# Outputs: data/nmf_score_correspondence.tsv
#          data/score_excluding_high_background.tsv  held-out score paired counts without the
#                                          high-background (likely batch) patients

suppressPackageStartupMessages(library(data.table))

OUT_DIR <- "data"
w  <- fread(file.path(OUT_DIR, "final_all_mb_motif_weights.tsv"))
wf <- fread(file.path(OUT_DIR, "crossfit_global_motif_weights.tsv"))
sc <- fread(file.path(OUT_DIR, "crossfit_global_motif_scores.tsv"))
W  <- fread(file.path(OUT_DIR, "nmf_profiles.tsv")); Wm <- as.matrix(W[, -1]); rownames(Wm) <- W$motif
Wm <- Wm[w$motif, ]
labels <- fread(file.path(OUT_DIR, "nmf_profile_labels.tsv"))
t_members <- strsplit(labels[quantity == "T_group", members], "\\+")[[1]]
profiles <- colnames(Wm)

fold_r <- sapply(sort(unique(wf$fold)), function(f) cor(w$chemo_weight, wf[fold == f][match(w$motif, motif), chemo_weight]))
Lr <- log(Wm) - rowMeans(log(Wm))
own <- colnames(Lr)[max.col(Lr)]
own_group <- ifelse(own %in% t_members, "T_group", own)

rows <- list()
for (wc in c("chemo_weight", "postrt_weight")) {
  for (p in profiles) rows[[length(rows) + 1L]] <- data.table(
    level = "motif", weights = wc, quantity = p, statistic = "pearson_r_weight_vs_distinctiveness", value = cor(w[[wc]], Lr[, p]))
  for (p in profiles) rows[[length(rows) + 1L]] <- data.table(
    level = "motif", weights = wc, quantity = p, statistic = "spearman_rho_weight_vs_distinctiveness", value = cor(w[[wc]], Lr[, p], method = "spearman"))
  for (dirn in c("negative", "positive")) {
    o <- if (dirn == "negative") order(w[[wc]]) else order(-w[[wc]])
    tab <- table(factor(own_group[o[1:25]], levels = c(setdiff(profiles, t_members), "T_group")))
    rows[[length(rows) + 1L]] <- data.table(level = "motif", weights = wc, quantity = names(tab),
                                            statistic = sprintf("n_of_top25_%s_weights_most_distinctive", dirn), value = as.numeric(tab))
  }
}
rows[[length(rows) + 1L]] <- data.table(level = "motif", weights = "chemo_weight", quantity = "all",
                                        statistic = "min_correlation_locked_vs_fold_weights", value = min(fold_r))

H <- fread(file.path(OUT_DIR, "nmf_contributions.tsv"))
H[, T_group := rowSums(.SD), .SDcols = t_members]
d <- merge(sc[, .(sample, patient, timepoint, chemo_score)], H[, c("sample", profiles, "T_group"), with = FALSE], by = "sample")
b <- d[timepoint == "baseline"]
for (tp in c("post-rt", "mid-chemo")) {
  f <- merge(d[timepoint == tp], b, by = "patient", suffixes = c("", "_b"))
  ds <- f$chemo_score - f$chemo_score_b
  dP <- sapply(c(profiles, "T_group"), function(p) f[[p]] - f[[paste0(p, "_b")]])
  for (p in colnames(dP)) rows[[length(rows) + 1L]] <- data.table(
    level = sprintf("within-patient change, %s vs baseline (n = %d)", tp, nrow(f)), weights = "chemo_weight (locked score)",
    quantity = p, statistic = "pearson_r_score_change_vs_contribution_change", value = cor(ds, dP[, p]))
  fit <- lm(ds ~ dP[, profiles[-length(profiles)]])
  rows[[length(rows) + 1L]] <- data.table(
    level = sprintf("within-patient change, %s vs baseline (n = %d)", tp, nrow(f)), weights = "chemo_weight (locked score)",
    quantity = "all profiles", statistic = "r_squared_score_change_on_contribution_changes", value = summary(fit)$r.squared)
}
out <- rbindlist(rows)

hb <- fread(file.path(OUT_DIR, "nmf_high_background_patients.tsv"))$patient
sb <- sc[timepoint == "baseline", .(patient, base = chemo_score)]
ex <- rbindlist(lapply(c("post-rt", "mid-chemo"), function(tp) rbindlist(lapply(c("all patients", "excluding high-background"), function(set) {
  f <- merge(sc[timepoint == tp, .(patient, chemo_score)], sb, by = "patient")
  if (set != "all patients") f <- f[!patient %in% hb]
  dy <- f$chemo_score - f$base
  data.table(contrast = paste(tp, "vs baseline"), set = set, n_pairs = length(dy), n_up = sum(dy > 0),
             median_change = median(dy), sign_p = binom.test(sum(dy > 0), sum(dy != 0))$p.value)
}))))
ex[, excluded_patients := paste(hb, collapse = ",")]
fwrite(ex, file.path(OUT_DIR, "score_excluding_high_background.tsv"), sep = "\t")
print(ex, digits = 3)
fwrite(out, file.path(OUT_DIR, "nmf_score_correspondence.tsv"), sep = "\t")
print(out[weights != "postrt_weight"], digits = 3)
