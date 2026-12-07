# 49_host_origin_consolidation.R
#
# Consolidates the host-origin and outcome-magnitude evidence onto the CURRENT
# cross-fitted motif scores (script 21). Replaces the ad hoc scoping numbers that
# previously appeared in docs/FINDINGS_full_abstract.md, and supersedes the
# score/fraction correlations in score_frac_correlation.tsv [14], which were
# computed from transfer_scores_locked.tsv rather than the cross-fitted scores.
#
# 2026-09-24 revision: every analysis now uses the single locked score reported in the
# manuscript (the patient-held-out mid-chemotherapy weight vector, chemo_score, applied
# to every post-baseline sample). MRD comes from the rebuilt clinical map (corrected
# SJMB03 phase order). The low-tumour-signal section reports strata that constrain the
# baseline sample as well as the follow-up sample, and the dilution table gains
# baseline tumour-fraction tertile medians for both contrasts.
#
# Inputs:  data/crossfit_global_motif_scores.tsv
#          data/clinical_sample_map.tsv
#          data/cn_dosage_slope_per_patient.tsv
# Outputs: data/host_origin_dilution_test.tsv
#          data/host_origin_lowfrac_stratum.tsv
#          data/host_origin_trajectory.tsv
#          data/host_origin_modality_contrast.tsv
#          data/host_origin_outcome_magnitude.tsv
#          data/host_origin_regional_observed.tsv

suppressMessages({library(data.table); library(pROC)})

# Run from the repository root, as with the other validation scripts.
OUT_DIR <- "data"
stopifnot(dir.exists(OUT_DIR))

scores   <- fread(file.path(OUT_DIR, "crossfit_global_motif_scores.tsv"))
clinical <- fread(file.path(OUT_DIR, "clinical_sample_map.tsv"))

m <- merge(scores, clinical[, .(sample, MRD)], by = "sample", all.x = TRUE)
base <- m[timepoint == "baseline", .(patient, b_chemo = chemo_score,
                                     b_postrt = postrt_score, b_FRAC = FRAC,
                                     b_MRD = MRD)]
fu <- merge(m[timepoint != "baseline"], base, by = "patient")
fu[, delta_chemo  := chemo_score  - b_chemo]
fu[, delta_postrt := postrt_score - b_postrt]
# Single locked score for every timepoint, matching the manuscript and Figs 3 and S1.
fu[, delta := delta_chemo]

PRIMARY <- c("mid-chemo", "post-rt")

## ---------------------------------------------------------------- 1. dilution
# A tumour-only mechanism implies delta = f * delta_tumour, i.e. intercept 0 and
# slope equal to the per-tumour-molecule effect. A host-dominated mechanism
# implies a positive intercept and a slope near zero.
# Equal-count tertiles of baseline tumour fraction (same cut rule as pandas qcut).
tert <- function(x) as.integer(cut(x, quantile(x, c(0, 1/3, 2/3, 1)), include.lowest = TRUE))
dil <- rbindlist(lapply(PRIMARY, function(tp) {
  d <- fu[timepoint == tp]
  f <- lm(delta ~ b_FRAC, data = d); ci <- confint(f)
  data.table(
    contrast = tp, n_pairs = nrow(d),
    intercept = coef(f)[1], intercept_lo = ci[1, 1], intercept_hi = ci[1, 2],
    slope = coef(f)[2], slope_lo = ci[2, 1], slope_hi = ci[2, 2],
    median_delta = median(d$delta),
    median_baseline_frac = median(d$b_FRAC),
    p90_baseline_frac = quantile(d$b_FRAC, 0.9),
    # upper bound on the share of the observed shift attributable to tumour DNA
    max_tumour_share_at_median = 100 * ci[2, 2] * median(d$b_FRAC) / median(d$delta),
    max_tumour_share_at_p90 = 100 * ci[2, 2] * quantile(d$b_FRAC, 0.9) / median(d$delta),
    spearman_rho_baseline_frac = cor(d$delta, d$b_FRAC, method = "spearman"),
    spearman_p_baseline_frac = cor.test(d$delta, d$b_FRAC, method = "spearman")$p.value,
    spearman_rho_delta_frac = cor(d$delta, d$FRAC - d$b_FRAC, method = "spearman"),
    spearman_p_delta_frac = cor.test(d$delta, d$FRAC - d$b_FRAC, method = "spearman")$p.value,
    tertile_median_low  = median(d$delta[tert(d$b_FRAC) == 1L]),
    tertile_median_mid  = median(d$delta[tert(d$b_FRAC) == 2L]),
    tertile_median_high = median(d$delta[tert(d$b_FRAC) == 3L]))
}))
fwrite(dil, file.path(OUT_DIR, "host_origin_dilution_test.tsv"), sep = "\t")

## ------------------------------------------------- 2. low-tumour-signal strata
# A paired change is follow-up minus baseline, so a stratum that constrains only the
# follow-up sample selects patients whose tumour signal cleared -- exactly where a
# tumour-derived change is expected. The informative strata constrain both samples.
# MRD is the published call in reviewed.csv (copy-number detection on the same
# low-pass libraries; detection limit ~10% tumour for broad CNVs), never re-derived.
stratum_row <- function(label, low) {
  per_pat <- low[, .(delta = median(delta), n_samples = .N), by = patient]
  k <- sum(per_pat$delta > 0); n <- nrow(per_pat)
  bt <- if (n > 0) binom.test(k, n) else NULL
  data.table(
    stratum = label, n_pairs = nrow(low), n_patients = n, n_patients_up = k,
    concordance = if (n) k / n else NA_real_,
    ci_low = if (n) bt$conf.int[1] else NA_real_,
    ci_high = if (n) bt$conf.int[2] else NA_real_,
    sign_p = if (n) bt$p.value else NA_real_,
    median_delta = if (n) median(low$delta) else NA_real_,
    median_baseline_frac = if (n) median(low$b_FRAC) else NA_real_,
    n_patients_baseline_frac_gt_5pct = uniqueN(low[b_FRAC > 0.05, patient]),
    timepoints = paste(sort(unique(low$timepoint)), collapse = "; "))
}
low_out <- rbind(
  stratum_row("Follow-up MRD-negative and tumour fraction < 2% (baseline unconstrained), all post-baseline timepoints",
              fu[MRD == "Negative" & FRAC < 0.02]),
  stratum_row("Baseline and follow-up both tumour fraction < 5%, all post-baseline timepoints",
              fu[FRAC < 0.05 & b_FRAC < 0.05]),
  stratum_row("Baseline and follow-up both tumour fraction < 5%, mid-chemo",
              fu[timepoint == "mid-chemo" & FRAC < 0.05 & b_FRAC < 0.05]),
  stratum_row("Baseline and follow-up both tumour fraction < 5%, post-rt",
              fu[timepoint == "post-rt" & FRAC < 0.05 & b_FRAC < 0.05]),
  stratum_row("Baseline and follow-up both MRD-negative, all post-baseline timepoints",
              fu[MRD == "Negative" & b_MRD == "Negative"]),
  stratum_row("Baseline and follow-up both MRD-negative and tumour fraction < 5%, all post-baseline timepoints",
              fu[MRD == "Negative" & b_MRD == "Negative" & FRAC < 0.05 & b_FRAC < 0.05]))
fwrite(low_out, file.path(OUT_DIR, "host_origin_lowfrac_stratum.tsv"), sep = "\t")

## -------------------------------------------------------------- 3. trajectory
traj <- fu[, {
  bt <- if (.N >= 2) binom.test(sum(delta_chemo > 0), .N) else NULL
  .(n_pairs = .N, n_up = sum(delta_chemo > 0), concordance = mean(delta_chemo > 0),
    ci_low = if (is.null(bt)) NA_real_ else bt$conf.int[1],
    ci_high = if (is.null(bt)) NA_real_ else bt$conf.int[2],
    median_delta = median(delta_chemo))
}, by = timepoint][order(-n_pairs)]
fwrite(traj, file.path(OUT_DIR, "host_origin_trajectory.tsv"), sep = "\t")

# modality contrast: both samples are post-baseline, so a baseline-specific
# pre-analytical difference cannot generate a difference here.
w <- merge(fu[timepoint == "mid-chemo", .(patient, d_mid = delta)],
           fu[timepoint == "post-rt",  .(patient, d_post = delta)], by = "patient")
modality <- data.table(
  comparison = "mid-chemo vs post-rt, within patient",
  n_pairs = nrow(w), median_difference = median(w$d_mid - w$d_post),
  wilcoxon_p = wilcox.test(w$d_mid, w$d_post, paired = TRUE)$p.value)
fwrite(modality, file.path(OUT_DIR, "host_origin_modality_contrast.tsv"), sep = "\t")

## ------------------------------------------------------ 4. outcome magnitude
# panel encodes eventual outcome (B = relapsed/refractory, C = no progression).
# It is also a covariate in weight learning [21], which removes between-group
# mean differences and therefore makes this comparison conservative.
out <- rbindlist(lapply(PRIMARY, function(tp) {
  d <- fu[timepoint == tp & panel %in% c("B", "C")]
  d[, panel := factor(panel, levels = c("C", "B"))]
  f <- lm(delta ~ panel + b_FRAC + log(TOTAL_COV) + subtype, data = d)
  cs <- summary(f)$coefficients; ci <- confint(f)
  r <- roc(d$panel, d$delta, quiet = TRUE, direction = "<")
  a <- ci.auc(r)
  data.table(
    contrast = tp, n_relapsed = sum(d$panel == "B"), n_no_progression = sum(d$panel == "C"),
    median_delta_relapsed = median(d$delta[d$panel == "B"]),
    median_delta_no_progression = median(d$delta[d$panel == "C"]),
    unadjusted_wilcoxon_p = wilcox.test(delta ~ panel, data = d)$p.value,
    adjusted_effect = cs["panelB", 1], adjusted_se = cs["panelB", 2],
    adjusted_lo = ci["panelB", 1], adjusted_hi = ci["panelB", 2],
    adjusted_p = cs["panelB", 4],
    auc_relapse = 1 - as.numeric(auc(r)),
    auc_lo = 1 - a[3], auc_hi = 1 - a[1])
}))
fwrite(out, file.path(OUT_DIR, "host_origin_outcome_magnitude.tsv"), sep = "\t")

## ------------------------------------------- 5. observed regional low-dosage
# Report the OBSERVED mean change in low-log-R bins (d_low) rather than the
# model-extrapolated anchor L. d_low requires no extrapolation and is therefore
# unaffected by the anchor_is_deleted eligibility check.
cn <- fread(file.path(OUT_DIR, "cn_dosage_slope_per_patient.tsv"))[status == "ok"]
reg <- cn[, {
  b_low  <- binom.test(sum(d_low  > 0, na.rm = TRUE), sum(!is.na(d_low)))
  b_high <- binom.test(sum(d_high > 0, na.rm = TRUE), sum(!is.na(d_high)))
  .(n_patients = .N,
    n_up_low = sum(d_low > 0, na.rm = TRUE), n_eval_low = sum(!is.na(d_low)),
    sign_p_low = b_low$p.value, median_d_low = median(d_low, na.rm = TRUE),
    n_up_high = sum(d_high > 0, na.rm = TRUE), n_eval_high = sum(!is.na(d_high)),
    sign_p_high = b_high$p.value, median_d_high = median(d_high, na.rm = TRUE),
    median_d_neut = median(d_neut, na.rm = TRUE),
    wilcoxon_high_vs_low_p = wilcox.test(d_high, d_low, paired = TRUE)$p.value,
    cor_L_with_d_neut = cor(L_abs, d_neut, use = "complete.obs"),
    median_baseline_frac = median(frac_base, na.rm = TRUE))
}, by = phase]
fwrite(reg, file.path(OUT_DIR, "host_origin_regional_observed.tsv"), sep = "\t")

cat("Wrote 5 tables to", OUT_DIR, "\n")
print(dil[, .(contrast, intercept, slope, max_tumour_share_at_median)])
print(low_out[, .(n_patients, n_patients_up, sign_p, median_delta)])
print(out[, .(contrast, adjusted_effect, adjusted_p, auc_relapse)])
print(reg[, .(phase, n_up_low, n_eval_low, n_up_high, n_eval_high, wilcoxon_high_vs_low_p)])
