#!/usr/bin/env Rscript
# 56_duplicate_adjusted_motifs.R
#
# Does adjusting for library duplication remove the per-motif treatment effects?
# Coordinate-duplicate fraction (dup_frac) is the proxy for amplification (see script 53).
#
# 1. Per-motif mixed models as in 50_per_motif_treatment_effects.R (REML;
#    clr ~ timepoint + FRAC + log(TOTAL_COV) + subtype + (1 | patient)), with and without
#    dup_frac. Counts of significant motifs, agreement of the effect vectors, and the
#    148-motif replication rule re-applied with the duplicate-adjusted mixed model.
# 2. Per-motif paired regression: the within-patient CLR change regressed on the changes in
#    dup_frac, FRAC and log coverage; the intercept is the change expected with no change in
#    any of them.
# 3. Does duplication move the score where timepoint does not? Among post-baseline samples,
#    (a) within each timepoint across patients, and (b) within patient between two
#    post-baseline samples (post-rt -> mid-chemo, mid-chemo -> end-tx, end-tx -> 3m off).
# 4. Pairs in which duplication did not rise (follow-up dup_frac <= baseline + 0.05).
#
# Run from the repository root.
# Inputs:  data/meta.rds, data/motif5_mat.rds, data/per_motif_treatment_effects.tsv,
#          data/crossfit_global_motif_scores.tsv, data/dedup_motif_pipeline_correlations.tsv
# Outputs: data/per_motif_duplicate_adjusted.tsv
#          data/duplicate_adjusted_motif_summary.tsv
#          data/duplicate_vs_score_post_baseline.tsv

suppressPackageStartupMessages({library(data.table); library(lmerTest)})

OUT_DIR <- "data"
MB  <- c("SHH", "G3", "G4", "WNT")
TPS <- c("baseline", "post-rt", "mid-chemo")
Q_CUT <- 0.01

meta <- as.data.table(readRDS(file.path(OUT_DIR, "meta.rds")))
m5   <- readRDS(file.path(OUT_DIR, "motif5_mat.rds"))
dup  <- fread(file.path(OUT_DIR, "dedup_motif_pipeline_correlations.tsv"))[
  , .(sample, dup_frac = coordinate_duplicate_fraction)]
orig <- fread(file.path(OUT_DIR, "per_motif_treatment_effects.tsv"))

meta <- meta[subtype %in% MB & timepoint %in% TPS & !is.na(FRAC) & !is.na(TOTAL_COV) &
             !is.na(patient) & sample %in% rownames(m5)]
meta <- merge(meta, dup, by = "sample")
meta[, timepoint := factor(timepoint, levels = TPS)]
meta[, subtype := factor(subtype)]
X <- m5[meta$sample, , drop = FALSE]; X <- X / rowSums(X)
clr <- log(X) - rowMeans(log(X))

## -------------------------------------------------------- 1 and 2. per motif
pair_tab <- function(tp) {
  merge(meta[timepoint == tp, .(patient, s_fu = sample, dup_fu = dup_frac, f_fu = FRAC, c_fu = TOTAL_COV)],
        meta[timepoint == "baseline", .(patient, s_b = sample, dup_b = dup_frac, f_b = FRAC, c_b = TOTAL_COV)],
        by = "patient")
}
pairs <- list(`mid-chemo` = pair_tab("mid-chemo"), `post-rt` = pair_tab("post-rt"))

res <- rbindlist(lapply(colnames(clr), function(mo) {
  d <- copy(meta)[, y := clr[, mo]]
  ctl <- lmerControl(check.conv.singular = "ignore")
  cf0 <- summary(suppressMessages(lmer(y ~ timepoint + FRAC + log(TOTAL_COV) + subtype + (1 | patient),
                                       data = d, control = ctl)))$coefficients
  cf1 <- summary(suppressMessages(lmer(y ~ timepoint + FRAC + log(TOTAL_COV) + dup_frac + subtype + (1 | patient),
                                       data = d, control = ctl)))$coefficients
  out <- list(motif = mo, dup_coef = cf1["dup_frac", "Estimate"], dup_p = cf1["dup_frac", "Pr(>|t|)"])
  for (tp in c("mid-chemo", "post-rt")) {
    key <- if (tp == "mid-chemo") "mid" else "postrt"; term <- paste0("timepoint", tp)
    out[[paste0(key, "_lmm_clr")]]    <- cf0[term, "Estimate"]
    out[[paste0(key, "_lmm_p")]]      <- cf0[term, "Pr(>|t|)"]
    out[[paste0(key, "_dupadj_clr")]] <- cf1[term, "Estimate"]
    out[[paste0(key, "_dupadj_p")]]   <- cf1[term, "Pr(>|t|)"]
    pr <- pairs[[tp]]
    dy <- clr[pr$s_fu, mo] - clr[pr$s_b, mo]
    f <- lm(dy ~ I(pr$dup_fu - pr$dup_b) + I(pr$f_fu - pr$f_b) + I(log(pr$c_fu) - log(pr$c_b)))
    cs <- summary(f)$coefficients
    out[[paste0(key, "_paired_intercept")]]   <- cs[1, 1]
    out[[paste0(key, "_paired_intercept_p")]] <- cs[1, 4]
    out[[paste0(key, "_paired_median")]]      <- median(dy)
    out[[paste0(key, "_paired_wilcox_p")]]    <- wilcox.test(dy, exact = FALSE)$p.value
  }
  as.data.table(out)
}))
for (key in c("mid", "postrt")) {
  for (v in c("lmm", "dupadj", "paired_intercept", "paired_wilcox")) {
    res[, paste0(key, "_", v, "_q") := p.adjust(get(paste0(key, "_", v, "_p")), "BH")]
  }
  res[, paste0(key, "_call_dupadj") := fifelse(
    get(paste0(key, "_dupadj_q")) < Q_CUT & get(paste0(key, "_paired_wilcox_q")) < Q_CUT &
      sign(get(paste0(key, "_dupadj_clr"))) == sign(get(paste0(key, "_paired_median"))),
    fifelse(get(paste0(key, "_dupadj_clr")) > 0, "up", "down"), "ns")]
}
res[, dup_q := p.adjust(dup_p, "BH")]
res[, replicated_dupadj := fifelse(mid_call_dupadj != "ns" & mid_call_dupadj == postrt_call_dupadj,
                                   mid_call_dupadj, "no")]
res <- merge(res, orig[, .(motif, replicated_original = replicated)], by = "motif")
fwrite(res, file.path(OUT_DIR, "per_motif_duplicate_adjusted.tsv"), sep = "\t")

summ <- rbindlist(lapply(c("mid", "postrt"), function(key) {
  a <- res[[paste0(key, "_lmm_clr")]]; b <- res[[paste0(key, "_dupadj_clr")]]
  data.table(
    contrast = if (key == "mid") "mid-chemo" else "post-rt",
    n_q05_unadjusted = sum(res[[paste0(key, "_lmm_q")]] < 0.05),
    n_q05_dup_adjusted = sum(res[[paste0(key, "_dupadj_q")]] < 0.05),
    n_q05_paired_intercept = sum(res[[paste0(key, "_paired_intercept_q")]] < 0.05),
    r_effects_adjusted_vs_unadjusted = cor(a, b),
    slope_adjusted_on_unadjusted = unname(coef(lm(b ~ a))[2]),
    sign_agreement = mean(sign(a) == sign(b)),
    n_motifs_dup_coef_q05 = sum(res$dup_q < 0.05))
}))
summ[, replicated_original := res[replicated_original != "no", .N]]
summ[, replicated_dup_adjusted := res[replicated_dupadj != "no", .N]]
summ[, replicated_both := res[replicated_dupadj != "no" & replicated_dupadj == replicated_original, .N]]
fwrite(summ, file.path(OUT_DIR, "duplicate_adjusted_motif_summary.tsv"), sep = "\t")

## --------------------------------- 3 and 4. duplication vs score after baseline
S <- merge(fread(file.path(OUT_DIR, "crossfit_global_motif_scores.tsv")), dup, by = "sample")
rows <- list()
for (tp in c("baseline", "post-rt", "mid-chemo", "end-tx", "3m off")) {
  z <- S[timepoint == tp]
  ct <- cor.test(z$dup_frac, z$chemo_score, method = "spearman", exact = FALSE)
  sl <- coef(summary(lm(chemo_score ~ dup_frac + FRAC + log(TOTAL_COV), data = z)))["dup_frac", ]
  rows[[length(rows) + 1L]] <- data.table(
    analysis = "across patients, within timepoint", comparison = tp, n = nrow(z),
    dup_range = sprintf("%.2f-%.2f", min(z$dup_frac), max(z$dup_frac)),
    spearman_rho = unname(ct$estimate), spearman_p = ct$p.value,
    slope_per_unit_dup = sl[1], slope_p = sl[4])
}
for (pp in list(c("post-rt", "mid-chemo"), c("mid-chemo", "end-tx"), c("end-tx", "3m off"))) {
  z <- merge(S[timepoint == pp[1], .(patient, s1 = chemo_score, d1 = dup_frac)],
             S[timepoint == pp[2], .(patient, s2 = chemo_score, d2 = dup_frac)], by = "patient")
  ct <- cor.test(z$d2 - z$d1, z$s2 - z$s1, method = "spearman", exact = FALSE)
  sl <- coef(summary(lm(I(s2 - s1) ~ I(d2 - d1), data = z)))[2, ]
  rows[[length(rows) + 1L]] <- data.table(
    analysis = "within patient, between two post-baseline samples",
    comparison = paste(pp, collapse = " -> "), n = nrow(z),
    dup_range = sprintf("change %.2f to %.2f", min(z$d2 - z$d1), max(z$d2 - z$d1)),
    spearman_rho = unname(ct$estimate), spearman_p = ct$p.value,
    slope_per_unit_dup = sl[1], slope_p = sl[4])
}
base <- S[timepoint == "baseline", .(patient, b_score = chemo_score, b_dup = dup_frac)]
for (tp in c("post-rt", "mid-chemo")) {
  z <- merge(S[timepoint == tp, .(patient, score = chemo_score, dup_frac)], base, by = "patient")
  z <- z[dup_frac <= b_dup + 0.05]
  k <- sum(z$score > z$b_score)
  rows[[length(rows) + 1L]] <- data.table(
    analysis = "pairs in which duplication did not rise (follow-up <= baseline + 0.05)",
    comparison = tp, n = nrow(z), dup_range = sprintf("%d of %d scores rose", k, nrow(z)),
    spearman_rho = NA_real_, spearman_p = if (nrow(z)) binom.test(k, nrow(z))$p.value else NA_real_,
    slope_per_unit_dup = median(z$score - z$b_score), slope_p = NA_real_)
}
post <- rbindlist(rows)
fwrite(post, file.path(OUT_DIR, "duplicate_vs_score_post_baseline.tsv"), sep = "\t")

print(summ); print(post)
