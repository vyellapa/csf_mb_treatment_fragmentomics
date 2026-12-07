#!/usr/bin/env Rscript
# 61_duplicate_fraction_models.R (formerly 53_surgery_interval_and_duplicates.R)
#
# Two alternative explanations for the paired score change, tested on the locked
# patient-held-out score (chemo_score from 21_crossfit_global_motif.R).
#
# 1. Post-operative baseline. On SJMB03 the baseline CSF is the post-operative staging
#    lumbar puncture (median 18 days after resection; Liu et al. 2021). If recovery from
#    surgery moves the score, baseline samples drawn later after surgery should already
#    score higher, and patients with a later baseline should show a smaller change.
#    Days are measured from diagnosis (reviewed.csv time_years_approx x 365.25).
#
# 2. Library amplification. PCR cycle numbers were set per library by a pilot qPCR and
#    are not available. The coordinate-duplicate fraction (fragments sharing chromosome,
#    start, end and strand; compact_break_sites.py) is used as a proxy. Tested three ways:
#    duplicate fraction by timepoint; a sample-level mixed model of the score with and
#    without duplicate fraction; and a paired regression of the change on the change in
#    duplicate fraction, tumour fraction and log coverage, whose intercept is the change
#    expected with no change in any of them.
#
# Run from the repository root.
# Inputs:  data/crossfit_global_motif_scores.tsv, data/clinical_sample_map.tsv,
#          data/dedup_motif_pipeline_correlations.tsv
# Outputs: data/surgery_interval_baseline_dupadj.tsv (surgery-interval rows with and without duplicate fraction)
#          data/duplicate_fraction_by_timepoint.tsv
#          data/duplicate_adjusted_treatment_effect.tsv

suppressPackageStartupMessages({
  library(data.table)
  library(lme4)
  library(lmerTest)
})

OUT_DIR <- "data"
PRIMARY_TP <- c("baseline", "post-rt", "mid-chemo")

scores <- fread(file.path(OUT_DIR, "crossfit_global_motif_scores.tsv"))
clin <- fread(file.path(OUT_DIR, "clinical_sample_map.tsv"))[, .(sample, time_years_approx)]
dup <- fread(file.path(OUT_DIR, "dedup_motif_pipeline_correlations.tsv"))[
  , .(sample, dup_frac = coordinate_duplicate_fraction)]

d <- merge(scores, clin, by = "sample", all.x = TRUE)
d <- merge(d, dup, by = "sample", all.x = TRUE)
d[, days := 365.25 * time_years_approx]
d[, log_cov := log(TOTAL_COV)]
if (d[is.na(dup_frac), .N] > 0) stop("Missing duplicate fraction for some libraries")

## ------------------------------------------------ 1. post-operative baseline
b <- d[timepoint == "baseline" & is.finite(days)]
f_unadj <- cor.test(b$days, b$chemo_score, method = "spearman", exact = FALSE)
f_adj0 <- lm(chemo_score ~ days + FRAC + log_cov, data = b)
cf0 <- summary(f_adj0)$coefficients; ci0 <- confint(f_adj0)
f_adj <- lm(chemo_score ~ days + FRAC + log_cov + dup_frac, data = b)
cf <- summary(f_adj)$coefficients; ci <- confint(f_adj)
f_dup <- cor.test(b$days, b$dup_frac, method = "spearman", exact = FALSE)

base <- d[timepoint == "baseline", .(patient, b_score = chemo_score, b_days = days)]
later <- lapply(c("post-rt", "mid-chemo"), function(tp) {
  z <- merge(d[timepoint == tp, .(patient, score = chemo_score)], base, by = "patient")
  z[, delta := score - b_score]
  ct <- cor.test(z$b_days, z$delta, method = "spearman", exact = FALSE)
  data.table(analysis = sprintf("change at %s vs days from diagnosis to baseline", tp),
             n = nrow(z), estimate = unname(ct$estimate), ci_lo = NA_real_,
             ci_hi = NA_real_, p = ct$p.value, note = "Spearman rho")
})
surgery <- rbind(
  data.table(analysis = "baseline score vs days from diagnosis", n = nrow(b),
             estimate = unname(f_unadj$estimate), ci_lo = NA_real_, ci_hi = NA_real_,
             p = f_unadj$p.value,
             note = sprintf("Spearman rho; baseline days median %.1f (range %.1f-%.1f)",
                            median(b$days), min(b$days), max(b$days))),
  data.table(analysis = "baseline score per 10 days, adjusted without duplicate fraction", n = nrow(b),
             estimate = 10 * cf0["days", 1], ci_lo = 10 * ci0["days", 1],
             ci_hi = 10 * ci0["days", 2], p = cf0["days", 4],
             note = "OLS: score ~ days + tumour fraction + log coverage; score in training-baseline SD"),
  data.table(analysis = "baseline duplicate fraction vs days from diagnosis", n = nrow(b),
             estimate = unname(f_dup$estimate), ci_lo = NA_real_, ci_hi = NA_real_,
             p = f_dup$p.value, note = "Spearman rho"),
  data.table(analysis = "baseline score per 10 days, adjusted", n = nrow(b),
             estimate = 10 * cf["days", 1], ci_lo = 10 * ci["days", 1],
             ci_hi = 10 * ci["days", 2], p = cf["days", 4],
             note = "OLS: score ~ days + tumour fraction + log coverage + duplicate fraction; score in training-baseline SD"),
  rbindlist(later))
fwrite(surgery, file.path(OUT_DIR, "surgery_interval_baseline_dupadj.tsv"), sep = "\t")  # renamed 2026-10-01 so the manuscript table from 53_surgery_interval.R is not overwritten

## ---------------------------------------------- 2. duplicates by timepoint
tp_order <- c("baseline", "post-rt", "mid-chemo", "end-tx", "3m off")
by_tp <- d[timepoint %in% tp_order, .(
  n = .N, median_dup_frac = median(dup_frac),
  q1 = quantile(dup_frac, 0.25), q3 = quantile(dup_frac, 0.75),
  rho_dup_score = cor(dup_frac, chemo_score, method = "spearman")), by = timepoint]
by_tp[, timepoint := factor(timepoint, levels = tp_order)]
setorder(by_tp, timepoint)
paired_dup <- rbindlist(lapply(c("post-rt", "mid-chemo"), function(tp) {
  z <- merge(d[timepoint == tp, .(patient, dup_frac)],
             d[timepoint == "baseline", .(patient, b_dup = dup_frac)], by = "patient")
  data.table(timepoint = tp, n_pairs = nrow(z), n_up = sum(z$dup_frac > z$b_dup),
             median_change = median(z$dup_frac - z$b_dup),
             wilcoxon_p = wilcox.test(z$dup_frac, z$b_dup, paired = TRUE, exact = FALSE)$p.value)
}))
by_tp <- merge(by_tp, paired_dup, by = "timepoint", all.x = TRUE, sort = FALSE)
fwrite(by_tp, file.path(OUT_DIR, "duplicate_fraction_by_timepoint.tsv"), sep = "\t")

## ------------------------------------------- 3. duplicate-adjusted effects
prim <- d[timepoint %in% PRIMARY_TP]
prim[, timepoint := factor(timepoint, levels = PRIMARY_TP)]
fit_lmm <- function(form) {
  cf <- coef(summary(lmerTest::lmer(form, data = prim, REML = FALSE)))
  rbindlist(lapply(c("timepointpost-rt", "timepointmid-chemo"), function(term)
    data.table(term, estimate = cf[term, "Estimate"], se = cf[term, "Std. Error"],
               p = cf[term, "Pr(>|t|)"])))
}
lmm <- rbind(
  fit_lmm(chemo_score ~ timepoint + FRAC + log_cov + (1 | patient))[
    , model := "mixed model: score ~ timepoint + tumour fraction + log coverage"],
  fit_lmm(chemo_score ~ timepoint + FRAC + log_cov + dup_frac + (1 | patient))[
    , model := "mixed model: + duplicate fraction"])
lmm[, `:=`(ci_lo = estimate - 1.96 * se, ci_hi = estimate + 1.96 * se, n = nrow(prim))]

paired_reg <- rbindlist(lapply(c("post-rt", "mid-chemo"), function(tp) {
  z <- merge(prim[timepoint == tp, .(patient, score = chemo_score, dup_frac, FRAC, log_cov)],
             prim[timepoint == "baseline", .(patient, b_score = chemo_score, b_dup = dup_frac,
                                             b_FRAC = FRAC, b_log_cov = log_cov)],
             by = "patient")
  z[, `:=`(delta = score - b_score, d_dup = dup_frac - b_dup,
           d_frac = FRAC - b_FRAC, d_log_cov = log_cov - b_log_cov)]
  f <- lm(delta ~ d_dup + d_frac + d_log_cov, data = z)
  cs <- summary(f)$coefficients; ci <- confint(f)
  data.table(
    model = "paired: change ~ change in duplicate fraction + tumour fraction + log coverage",
    term = c(sprintf("intercept (%s)", tp), sprintf("d_dup (%s)", tp)),
    estimate = cs[c("(Intercept)", "d_dup"), 1], se = cs[c("(Intercept)", "d_dup"), 2],
    p = cs[c("(Intercept)", "d_dup"), 4],
    ci_lo = ci[c("(Intercept)", "d_dup"), 1], ci_hi = ci[c("(Intercept)", "d_dup"), 2],
    n = nrow(z))
}))
effects <- rbind(lmm, paired_reg, use.names = TRUE)
setcolorder(effects, c("model", "term", "n", "estimate", "se", "ci_lo", "ci_hi", "p"))
fwrite(effects, file.path(OUT_DIR, "duplicate_adjusted_treatment_effect.tsv"), sep = "\t")

print(surgery); print(by_tp); print(effects)
