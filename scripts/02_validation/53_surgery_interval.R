#!/usr/bin/env Rscript
# 53_surgery_interval.R
#
# Post-operative baseline check on the locked patient-held-out score (chemo_score from
# 21_crossfit_global_motif.R). On SJMB03 the baseline CSF is the post-operative staging
# lumbar puncture (median 18 days after resection; Liu et al. 2021). If recovery from
# surgery moves the score, baseline samples drawn later after surgery should already score
# higher, and patients with a later baseline should show a smaller change.
# Days are measured from diagnosis (reviewed.csv time_years_approx x 365.25).
#
# Run from the repository root.
# Inputs:  data/crossfit_global_motif_scores.tsv, data/clinical_sample_map.tsv
# Output:  data/surgery_interval_baseline.tsv

suppressPackageStartupMessages(library(data.table))

OUT_DIR <- "data"

scores <- fread(file.path(OUT_DIR, "crossfit_global_motif_scores.tsv"))
clin <- fread(file.path(OUT_DIR, "clinical_sample_map.tsv"))[, .(sample, time_years_approx)]
d <- merge(scores, clin, by = "sample", all.x = TRUE)
d[, days := 365.25 * time_years_approx]
d[, log_cov := log(TOTAL_COV)]

b <- d[timepoint == "baseline" & is.finite(days)]
f_unadj <- cor.test(b$days, b$chemo_score, method = "spearman", exact = FALSE)
f_adj <- lm(chemo_score ~ days + FRAC + log_cov, data = b)
cf <- summary(f_adj)$coefficients; ci <- confint(f_adj)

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
  data.table(analysis = "baseline score per 10 days, adjusted", n = nrow(b),
             estimate = 10 * cf["days", 1], ci_lo = 10 * ci["days", 1],
             ci_hi = 10 * ci["days", 2], p = cf["days", 4],
             note = "OLS: score ~ days + tumour fraction + log coverage; score in training-baseline SD"),
  rbindlist(later))
fwrite(surgery, file.path(OUT_DIR, "surgery_interval_baseline.tsv"), sep = "\t")
print(surgery)
