# 50_per_motif_treatment_effects.R
#
# Which individual 5' 4-mer end motifs change after therapy? Run from the repository root.
#
# End-motif frequencies are compositional (they sum to one), so a rise in one motif
# forces falls elsewhere. Each motif is therefore analysed on the centred log-ratio
# (CLR) scale: its log frequency relative to the sample's geometric-mean motif.
#
# Per motif, two tests on the MB primary-timepoint libraries:
#   1. Mixed model: clr ~ timepoint + FRAC + log(TOTAL_COV) + subtype + (1 | patient)
#      BH FDR across 256 motifs, separately for mid-chemo and post-rt vs baseline.
#   2. Paired within-patient Wilcoxon on the CLR change from the patient's own
#      baseline, as an assumption-light check.
# A motif is called altered in a contrast when the mixed-model q < 0.01, the paired
# Wilcoxon q < 0.01 and both agree in direction. "Replicated" = altered, same
# direction, in both contrasts.
#
# This is a descriptive whole-cohort analysis. It is not held out and is not the
# validated score; that is the cross-fitted score in 21_crossfit_global_motif.R.
#
# Inputs:  data/motif5_mat.rds, data/meta.rds
# Outputs: data/per_motif_treatment_effects.tsv
#          data/per_motif_treatment_composition.tsv

suppressPackageStartupMessages({library(data.table); library(lmerTest)})

OUT_DIR <- "data"
MB  <- c("SHH", "G3", "G4", "WNT")
TPS <- c("baseline", "mid-chemo", "post-rt")
Q_CUT <- 0.01

meta <- as.data.table(readRDS(file.path(OUT_DIR, "meta.rds")))
m5   <- readRDS(file.path(OUT_DIR, "motif5_mat.rds"))
meta <- meta[subtype %in% MB & timepoint %in% TPS & !is.na(FRAC) & !is.na(TOTAL_COV) &
             !is.na(patient) & sample %in% rownames(m5)]
meta[, timepoint := factor(timepoint, levels = TPS)]
meta[, subtype := factor(subtype)]

X <- m5[meta$sample, , drop = FALSE]
X <- X / rowSums(X)
stopifnot(all(X > 0))
clr <- log(X) - rowMeans(log(X))
cat(sprintf("Libraries %d, patients %d, motifs %d\n", nrow(X), uniqueN(meta$patient), ncol(X)))

baseline_idx <- meta[timepoint == "baseline", .(patient, bi = .I)]

res <- rbindlist(lapply(colnames(clr), function(mo) {
  d <- copy(meta)[, `:=`(y = clr[, mo], f = X[, mo])]
  fit <- suppressMessages(lmer(y ~ timepoint + FRAC + log(TOTAL_COV) + subtype + (1 | patient),
                               data = d, control = lmerControl(check.conv.singular = "ignore")))
  cf <- summary(fit)$coefficients
  out <- list(motif = mo)
  for (tp in c("mid-chemo", "post-rt")) {
    term <- paste0("timepoint", tp); key <- if (tp == "mid-chemo") "mid" else "postrt"
    fu <- d[timepoint == tp, .(patient, y_fu = y, f_fu = f)]
    pr <- merge(fu, d[timepoint == "baseline", .(patient, y_b = y, f_b = f)], by = "patient")
    dy <- pr$y_fu - pr$y_b
    out[[paste0(key, "_lmm_clr")]] <- cf[term, "Estimate"]
    out[[paste0(key, "_lmm_se")]]  <- cf[term, "Std. Error"]
    out[[paste0(key, "_lmm_p")]]   <- cf[term, "Pr(>|t|)"]
    out[[paste0(key, "_n_pairs")]] <- nrow(pr)
    out[[paste0(key, "_n_up")]]    <- sum(dy > 0)
    out[[paste0(key, "_paired_median_clr")]] <- median(dy)
    out[[paste0(key, "_paired_p")]] <- wilcox.test(dy, exact = FALSE)$p.value
    # interpretable scale: median within-patient percent change in raw frequency
    out[[paste0(key, "_paired_median_pct")]] <- 100 * median(pr$f_fu / pr$f_b - 1)
  }
  out$baseline_mean_freq <- mean(d[timepoint == "baseline", f])
  as.data.table(out)
}))

for (key in c("mid", "postrt")) {
  res[, paste0(key, "_lmm_q") := p.adjust(get(paste0(key, "_lmm_p")), "BH")]
  res[, paste0(key, "_paired_q") := p.adjust(get(paste0(key, "_paired_p")), "BH")]
  res[, paste0(key, "_call") := fifelse(
    get(paste0(key, "_lmm_q")) < Q_CUT & get(paste0(key, "_paired_q")) < Q_CUT &
      sign(get(paste0(key, "_lmm_clr"))) == sign(get(paste0(key, "_paired_median_clr"))),
    fifelse(get(paste0(key, "_lmm_clr")) > 0, "up", "down"), "ns")]
}
res[, replicated := fifelse(mid_call != "ns" & mid_call == postrt_call, mid_call, "no")]
res[, `:=`(base1 = substr(motif, 1, 1), base2 = substr(motif, 2, 2),
           cpg_start = substr(motif, 1, 2) == "CG",
           gc_count = nchar(gsub("[AT]", "", motif)))]
# fold change relative to geometric-mean motif, log2 scale, for reporting
res[, `:=`(mid_log2fc_clr = mid_lmm_clr / log(2), postrt_log2fc_clr = postrt_lmm_clr / log(2))]
setorder(res, mid_lmm_p)
fwrite(res, file.path(OUT_DIR, "per_motif_treatment_effects.tsv"), sep = "\t")

# composition of altered motifs
comp <- rbindlist(lapply(c("mid_call", "postrt_call", "replicated"), function(col) {
  rbind(
    res[, .(feature = "first base", level = base1, n = .N), by = .(call = get(col), base1)][, base1 := NULL],
    res[, .(feature = "GC count", level = as.character(gc_count), n = .N), by = .(call = get(col), gc_count)][, gc_count := NULL]
  )[, contrast := col]
}))
fwrite(comp, file.path(OUT_DIR, "per_motif_treatment_composition.tsv"), sep = "\t")

cat("\nCalls:\n"); print(res[, .N, by = .(mid_call, postrt_call)][order(-N)])
cat("\nReplicated by first base:\n"); print(dcast(res, base1 ~ replicated, value.var = "motif", fun.aggregate = length))
cat("\nMedian mid-chemo CLR effect by first base:\n"); print(res[, .(median_mid = median(mid_lmm_clr), median_post = median(postrt_lmm_clr)), by = base1])
