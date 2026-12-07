#!/usr/bin/env Rscript
# 23_nmf_patient_effects.R
#
# Treatment-associated change in CSF end-motif profile contributions from 03_nmf.R.
# Run from the repository root.
#
# Quantities: each profile's contribution (proportion of the library's motif profile, 0-1),
# plus the T-initiated group, the sum of the profiles whose dominant terminal base is T.
# At rank 5 two such profiles exist and are not reliably separated by patient resampling
# (see nmf_bootstrap_stability.tsv), so they are also analysed together.
#
# 1. Mixed model per quantity, covariates as in 50_per_motif_treatment_effects.R:
#        y ~ timepoint + FRAC + log(TOTAL_COV) + subtype + (1 | patient)
#    Sensitivity: the same model with eventual-outcome group (panel) added.
#    Coefficients are changes in proportion (x100 = percentage points) from baseline.
# 2. Paired within-patient changes from the patient's own baseline, and mid-chemotherapy
#    minus post-radiotherapy in patients sampled at both, with two-sided sign tests.
# 3. Patient-cluster bootstrap, 200 resamples, of the mixed-model effects.
# 4. Transfer checks. The fixed profiles are fitted to every library by constrained least
#    squares (contributions non-negative, summing to one; Zhou et al. 2023), without
#    refitting the profiles: low-tumour pairs (tumour fraction < 5% in both samples), other
#    embryonal tumours, end of therapy and off-therapy surveillance (excluding the 6-, 12-, 21-
#    and 27-month timepoints scheduled for high-risk patients only).
# 5. Rank sensitivity: the T-initiated group, and the component closest to each primary
#    profile, at the rank-3 and rank-7 fits and at every surveyed rank (2-10).
#
# Inputs:  data/nmf_contributions.tsv, data/nmf_profiles.tsv, data/nmf_profile_annotation.tsv,
#          data/nmf_model.rds, data/nmf_rank_survey_fits.rds, data/nmf_k3_*, data/nmf_k7_*,
#          data/motif5_mat.rds, data/meta.rds, data/clinical_sample_map.tsv
# Outputs: data/nmf_profile_labels.tsv
#          data/nmf_patient_lmm_effects.tsv
#          data/nmf_paired_changes.tsv
#          data/nmf_patient_effect_bootstrap_summary.tsv
#          data/nmf_projected_contributions.tsv
#          data/nmf_transfer_checks.tsv
#          data/nmf_rank_sensitivity.tsv
#          data/nmf_profile_entropy.tsv    evenness of each CSF profile and of Zhou's six F-profiles
#          data/nmf_high_background_patients.tsv  patients whose every library is dominated by the
#                                          unchanging background profile (a likely processing batch)
#          data/nmf_effects_excluding_high_background.tsv  mixed models and paired changes without them

suppressPackageStartupMessages({
  library(data.table)
  library(lme4)
  library(lmerTest)
  library(quadprog)
})

OUT_DIR <- "data"
MB <- c("SHH", "G3", "G4", "WNT")
NONMB <- c("ATRT", "ETMR", "PB_miRNA1", "PB_miRNA2")
TPS <- c("baseline", "mid-chemo", "post-rt")
TERMS <- c("timepointpost-rt", "timepointmid-chemo")
N_BOOT <- 200L
SEED <- 20260927L
LOW_TF <- 0.05

# ----- profiles and labels ---------------------------------------------------------------
read_W <- function(prefix) {
  W <- fread(file.path(OUT_DIR, paste0(prefix, "profiles.tsv")))
  Wm <- as.matrix(W[, -1]); rownames(Wm) <- W$motif; Wm
}
dominant_base <- function(Wm) {
  s <- sapply(c("A", "C", "G", "T"), function(b) colSums(Wm[substr(rownames(Wm), 1, 1) == b, , drop = FALSE]))
  if (is.null(dim(s))) s <- matrix(s, nrow = 1, dimnames = list(colnames(Wm), c("A", "C", "G", "T")))
  setNames(colnames(s)[max.col(s)], colnames(Wm))
}
Wm <- read_W("nmf_")
profiles <- colnames(Wm)
annot <- fread(file.path(OUT_DIR, "nmf_profile_annotation.tsv"))
dom <- dominant_base(Wm)
t_profiles <- names(dom)[dom == "T"]
GROUP <- "T_group"
labels <- data.table(
  quantity = c(profiles, GROUP),
  label = c(sprintf("%s (%s)", profiles,
                    sapply(strsplit(annot$distinctive_motifs[match(profiles, annot$profile)], ","),
                           function(x) paste(x[1:3], collapse = ", "))),
            sprintf("T-initiated (%s)", paste(t_profiles, collapse = " + "))),
  dominant_base = c(dom[profiles], "T"),
  members = c(profiles, paste(t_profiles, collapse = "+")))
fwrite(labels, file.path(OUT_DIR, "nmf_profile_labels.tsv"), sep = "\t")
cat("Quantities:\n"); print(labels)

add_group <- function(z, tp = t_profiles) { z[, (GROUP) := rowSums(.SD), .SDcols = tp]; z }
QUANT <- c(profiles, GROUP)

# Evenness (normalised Shannon entropy) of each profile; Zhou's F-profile VI is the nonspecific,
# evenly distributed profile, so this distinguishes "resembles VI" from "is as even as VI".
H_norm <- function(p) { p <- p[p > 0] / sum(p); -sum(p * log(p)) / log(256) }
Z <- fread(file.path(OUT_DIR, "zhou2023_fprofiles.tsv")); Zm <- as.matrix(Z[, -1])
fwrite(data.table(source = c(rep("CSF NMF", length(profiles)), rep("Zhou et al. 2023", ncol(Zm))),
                  profile = c(profiles, colnames(Zm)),
                  normalised_entropy = c(apply(Wm, 2, H_norm), apply(Zm, 2, H_norm))),
       file.path(OUT_DIR, "nmf_profile_entropy.tsv"), sep = "\t")

# ----- data --------------------------------------------------------------------------------
d <- add_group(fread(file.path(OUT_DIR, "nmf_contributions.tsv")))
panel_map <- fread(file.path(OUT_DIR, "clinical_sample_map.tsv"))[, .(sample, panel)]
d <- merge(d, panel_map, by = "sample", all.x = TRUE)
d[is.na(panel), panel := "unknown"]
d[, `:=`(timepoint = factor(timepoint, levels = TPS), subtype = factor(subtype),
         panel = factor(panel), log_cov = log(TOTAL_COV))]
cat(sprintf("\nLibraries %d, patients %d\n", nrow(d), uniqueN(d$patient)))

FORM <- c(primary = "y ~ timepoint + FRAC + log_cov + subtype + (1 | %s)",
          with_outcome_group = "y ~ timepoint + FRAC + log_cov + subtype + panel + (1 | %s)")
fit_q <- function(z, yv, model = "primary", patient_col = "patient") {
  z <- copy(z); z[, y := yv]
  fit <- tryCatch(suppressMessages(suppressWarnings(lmerTest::lmer(
    as.formula(sprintf(FORM[[model]], patient_col)), data = z, REML = FALSE,
    control = lmerControl(check.conv.singular = "ignore")))), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  coef(summary(fit))
}
lmm_rows <- function(z, q, model = "primary") {
  cf <- fit_q(z, z[[q]], model)
  data.table(quantity = q, term = TERMS, estimate = cf[TERMS, "Estimate"],
             se = cf[TERMS, "Std. Error"], p = cf[TERMS, "Pr(>|t|)"])
}
sign_row <- function(dy) {
  n_up <- sum(dy > 0); n_nz <- sum(dy != 0)
  data.table(n_pairs = length(dy), n_up = n_up, n_down = sum(dy < 0), median_change = median(dy),
             iqr_lo = unname(quantile(dy, 0.25)), iqr_hi = unname(quantile(dy, 0.75)),
             sign_p = if (n_nz > 0) binom.test(n_up, n_nz)$p.value else NA_real_)
}
pair_up <- function(z, tp_follow, tp_ref, q) {
  f <- merge(z[timepoint == tp_follow, c("patient", q), with = FALSE],
             z[timepoint == tp_ref, c("patient", q), with = FALSE], by = "patient", suffixes = c("", "_ref"))
  f[[q]] - f[[paste0(q, "_ref")]]
}

# ----- 1. mixed models ---------------------------------------------------------------------
effects <- rbindlist(lapply(names(FORM), function(m)
  rbindlist(lapply(QUANT, function(q) lmm_rows(d, q, m)[, model := m]))))
effects[, q := p.adjust(p, "BH"), by = model]
effects[, baseline_mean := sapply(quantity, function(x) mean(d[timepoint == "baseline"][[x]]))]
setcolorder(effects, c("model", "quantity"))
fwrite(effects, file.path(OUT_DIR, "nmf_patient_lmm_effects.tsv"), sep = "\t")

# ----- 2. paired changes -------------------------------------------------------------------
contrasts <- list(c("post-rt", "baseline"), c("mid-chemo", "baseline"), c("mid-chemo", "post-rt"))
paired <- rbindlist(lapply(contrasts, function(cc) rbindlist(lapply(QUANT, function(q)
  cbind(data.table(contrast = sprintf("%s vs %s", cc[1], cc[2]), quantity = q),
        sign_row(pair_up(d, cc[1], cc[2], q)))))))
fwrite(paired, file.path(OUT_DIR, "nmf_paired_changes.tsv"), sep = "\t")

# ----- 3. patient-cluster bootstrap ----------------------------------------------------------
patients <- unique(d$patient)
set.seed(SEED)
boot <- rbindlist(lapply(seq_len(N_BOOT), function(bi) {
  draw <- sample(patients, length(patients), replace = TRUE)
  z <- rbindlist(lapply(seq_along(draw), function(i) {
    x <- copy(d[patient == draw[i]]); x[, boot_patient := sprintf("b%03d_%03d", bi, i)]; x
  }))
  z[, subtype := droplevels(subtype)]
  rbindlist(lapply(QUANT, function(q) {
    cf <- fit_q(z, z[[q]], "primary", "boot_patient")
    if (is.null(cf)) return(NULL)
    data.table(bootstrap = bi, quantity = q, term = TERMS, estimate = cf[TERMS, "Estimate"])
  }))
}))
boot_summary <- merge(
  boot[, .(boot_ci_lo = quantile(estimate, 0.025), boot_ci_hi = quantile(estimate, 0.975),
           prop_negative = mean(estimate < 0), prop_positive = mean(estimate > 0), n_boot = .N),
       by = .(quantity, term)],
  effects[model == "primary", .(quantity, term, estimate, se, p, q)], by = c("quantity", "term"))
fwrite(boot_summary, file.path(OUT_DIR, "nmf_patient_effect_bootstrap_summary.tsv"), sep = "\t")

# ----- 4. transfer checks with fixed profiles ------------------------------------------------
deconvolve <- function(Fm, X) {
  K <- ncol(Fm); D <- crossprod(Fm); A <- cbind(rep(1, K), diag(K))
  P <- apply(X, 2, function(x) solve.QP(D, crossprod(Fm, x), A, c(1, rep(0, K)), meq = 1)$solution)
  P[P < 0] <- 0
  P <- sweep(P, 2, colSums(P), "/"); rownames(P) <- colnames(Fm); P
}
meta <- as.data.table(readRDS(file.path(OUT_DIR, "meta.rds")))
m5 <- readRDS(file.path(OUT_DIR, "motif5_mat.rds"))
meta <- meta[sample %in% rownames(m5) & !is.na(patient) & !is.na(timepoint)]
X <- t(m5[meta$sample, rownames(Wm)]); X <- sweep(X, 2, colSums(X), "/")
proj <- add_group(cbind(meta[, .(sample, patient, timepoint, subtype, FRAC)], t(deconvolve(Wm, X))))
fwrite(proj, file.path(OUT_DIR, "nmf_projected_contributions.tsv"), sep = "\t")
chk <- merge(proj[, c("sample", profiles), with = FALSE], d[, c("sample", profiles), with = FALSE], by = "sample")
proj_vs_fit <- sapply(profiles, function(p) cor(chk[[paste0(p, ".x")]], chk[[paste0(p, ".y")]]))
cat("\nFixed-profile fit vs NMF contributions, training libraries (r):\n"); print(round(proj_vs_fit, 3))

# 6, 12, 21 and 27 months were scheduled for high-risk patients alone; risk group is not in
# the analysis dataset, so those samples are left out.
off_tp <- setdiff(grep("off$", unique(proj$timepoint), value = TRUE),
                  c("6m off", "12m off", "21m off", "27m off"))
patient_median_vs_base <- function(z, tps, q) {
  b <- z[timepoint == "baseline", c("patient", q), with = FALSE]; setnames(b, q, "ref")
  f <- merge(z[timepoint %in% tps, c("patient", q), with = FALSE], b, by = "patient")
  f[, .(dy = median(get(q) - ref)), by = patient]$dy
}
low_pairs <- function(z, tp, q) {
  b <- z[timepoint == "baseline" & FRAC < LOW_TF, c("patient", q), with = FALSE]; setnames(b, q, "ref")
  f <- merge(z[timepoint == tp & FRAC < LOW_TF, c("patient", q), with = FALSE], b, by = "patient")
  f[[q]] - f$ref
}
mb <- proj[subtype %in% MB]; nonmb <- proj[subtype %in% NONMB]
transfer <- rbindlist(lapply(QUANT, function(q) rbindlist(list(
  cbind(check = "low tumour (TF < 5% both), post-rt vs baseline", unit = "pair", quantity = q, sign_row(low_pairs(mb, "post-rt", q))),
  cbind(check = "low tumour (TF < 5% both), mid-chemo vs baseline", unit = "pair", quantity = q, sign_row(low_pairs(mb, "mid-chemo", q))),
  cbind(check = "other embryonal tumours, post-rt vs baseline", unit = "pair", quantity = q, sign_row(pair_up(nonmb, "post-rt", "baseline", q))),
  cbind(check = "other embryonal tumours, mid-chemo vs baseline", unit = "pair", quantity = q, sign_row(pair_up(nonmb, "mid-chemo", "baseline", q))),
  cbind(check = "other embryonal tumours, either on-treatment window (patient median)", unit = "patient", quantity = q,
        sign_row(patient_median_vs_base(nonmb, c("post-rt", "mid-chemo"), q))),
  cbind(check = "medulloblastoma, end of therapy vs baseline", unit = "pair", quantity = q, sign_row(pair_up(mb, "end-tx", "baseline", q))),
  cbind(check = "medulloblastoma, off-therapy surveillance (patient median)", unit = "patient", quantity = q,
        sign_row(patient_median_vs_base(mb, off_tp, q)))))))
fwrite(transfer, file.path(OUT_DIR, "nmf_transfer_checks.tsv"), sep = "\t")

# ----- 5. rank sensitivity ------------------------------------------------------------------
sens_rows <- function(src, rank_k, Wk, Hk_dt) {
  dk <- merge(Hk_dt, d[, .(sample, patient, timepoint, subtype, FRAC, log_cov, panel)], by = "sample")
  comps <- colnames(Wk)
  domk <- dominant_base(Wk)
  tk <- names(domk)[domk == "T"]
  dk[, T_group_k := if (length(tk)) rowSums(.SD) else 0, .SDcols = tk]
  r <- cor(Wm, Wk)
  out <- list()
  if (length(tk)) out[[1]] <- data.table(quantity = GROUP, components = paste(tk, collapse = "+"), r_with_primary = NA_real_,
                                         yv = list(dk$T_group_k))
  for (p in profiles) {
    j <- which.max(r[p, ])
    out[[length(out) + 1L]] <- data.table(quantity = p, components = comps[j], r_with_primary = r[p, j], yv = list(dk[[comps[j]]]))
  }
  rbindlist(lapply(out, function(o) {
    dk[, yy := o$yv[[1]]]
    lm_ <- lmm_rows(dk, "yy")[, quantity := o$quantity]
    pr <- sign_row(pair_up(dk, "mid-chemo", "baseline", "yy"))
    cbind(data.table(source = src, rank = rank_k, components = o$components, r_with_primary = o$r_with_primary),
          lm_, mid_n_pairs = pr$n_pairs, mid_n_down = pr$n_down, mid_n_up = pr$n_up)
  }))
}
fit_samples <- readRDS(file.path(OUT_DIR, "nmf_model.rds"))$samples
S <- readRDS(file.path(OUT_DIR, "nmf_rank_survey_fits.rds"))
sens <- rbindlist(c(
  lapply(c(3L, 7L), function(k) {
    pre <- sprintf("nmf_k%d_", k)
    if (!file.exists(file.path(OUT_DIR, paste0(pre, "profiles.tsv")))) return(NULL)
    sens_rows(sprintf("fixed-rank fit, 200 runs (%s*)", pre), k, read_W(pre),
              fread(file.path(OUT_DIR, paste0(pre, "contributions.tsv")))[, c("sample", colnames(read_W(pre))), with = FALSE])
  }),
  list(sens_rows("primary fit, 200 runs", readRDS(file.path(OUT_DIR, "nmf_model.rds"))$K, Wm,
                 fread(file.path(OUT_DIR, "nmf_contributions.tsv"))[, c("sample", profiles), with = FALSE])),
  lapply(names(S), function(k) {
    Wk <- S[[k]]$W; Hk <- S[[k]]$H * colSums(Wk)
    Wk <- sweep(Wk, 2, colSums(Wk), "/"); Hk <- sweep(Hk, 2, colSums(Hk), "/")
    rownames(Wk) <- rownames(Wm); colnames(Wk) <- sprintf("C%d", seq_len(ncol(Wk)))
    Hdt <- data.table(sample = fit_samples, t(Hk)); setnames(Hdt, c("sample", colnames(Wk)))
    sens_rows("rank survey, best of runs", as.integer(k), Wk, Hdt)
  })))
fwrite(sens, file.path(OUT_DIR, "nmf_rank_sensitivity.tsv"), sep = "\t")

# ----- 6. high-background patients -----------------------------------------------------------
# The background profile is the one with no treatment change (|mid-chemo change| < 2 points).
# A few patients have it above 50% in every one of their libraries, at every timepoint; their
# libraries are consecutive in accession order, which suggests a processing batch. Because the
# excess is constant within patient it should cancel in within-patient comparisons; this checks that.
mid <- effects[model == "primary" & term == "timepointmid-chemo" & quantity %in% profiles]
background <- mid[abs(estimate) < 0.02, quantity]
HB_CUT <- 0.5
hb <- proj[subtype %in% MB, .(n_libraries = .N, min_background = min(.SD[[1]]), max_background = max(.SD[[1]]),
                                libraries = paste(sort(sample), collapse = ",")), by = patient, .SDcols = background[1]]
hb <- hb[min_background > HB_CUT]
hb[, background_profile := background[1]]
fwrite(hb, file.path(OUT_DIR, "nmf_high_background_patients.tsv"), sep = "\t")
cat("\nHigh-background patients:\n"); print(hb)
d_ex <- d[!patient %in% hb$patient]
ex <- rbind(
  rbindlist(lapply(QUANT, function(q) lmm_rows(d_ex, q)))[, `:=`(analysis = "mixed model", n_pairs = NA_integer_, n_up = NA_integer_)],
  rbindlist(lapply(contrasts[1:2], function(cc) rbindlist(lapply(QUANT, function(q) {
    s <- sign_row(pair_up(d_ex, cc[1], cc[2], q))
    data.table(quantity = q, term = paste0("timepoint", cc[1]), estimate = s$median_change, se = NA_real_, p = s$sign_p,
               analysis = "paired, median change and sign test", n_pairs = s$n_pairs, n_up = s$n_up)
  })))), fill = TRUE)
ex[, `:=`(excluded_patients = paste(hb$patient, collapse = ","), n_libraries = nrow(d_ex))]
fwrite(ex, file.path(OUT_DIR, "nmf_effects_excluding_high_background.tsv"), sep = "\t")

pd <- function(x) print(x, digits = 3)
cat("\nMixed-model effects (primary):\n"); pd(effects[model == "primary"])
cat("\nPaired changes:\n"); pd(paired)
cat("\nBootstrap:\n"); pd(boot_summary)
cat("\nTransfer checks:\n"); pd(transfer[, .(check, quantity, n_pairs, n_up, n_down, median_change, sign_p)])
cat("\nRank sensitivity, T/TG group, mid-chemo:\n")
pd(sens[quantity == GROUP & term == "timepointmid-chemo", .(source, rank, components, estimate, p, mid_n_down, mid_n_pairs)])
