#!/usr/bin/env Rscript
# 13_brain_origin_analysis.R
#
# Statistical analysis of brain-cell-of-origin CpG scores computed by
# 13_brain_origin.py (locus-specific CpG-end fraction at the 10 Lubotzky
# et al. 2022 brain-specific methylation marker loci).
#
# Requires: data/brain_origin_wide.tsv (from 13_brain_origin.py)
# Outputs:  data/brain_origin_signtest.tsv
#           figures/brain_origin_*.pdf

suppressPackageStartupMessages({
  library(data.table)
  library(lme4)
  library(lmerTest)
  library(ggplot2)
})

OUT_DIR <- "data"
FIG_DIR <- "figures"
dir.create(FIG_DIR, showWarnings = FALSE)

MB_SUBTYPES        <- c("SHH", "G3", "G4", "WNT")
TIMEPOINTS_PRIMARY <- c("baseline", "mid-chemo", "post-rt")

# ── Load data ─────────────────────────────────────────────────────────────────
wide_raw <- fread(file.path(OUT_DIR, "brain_origin_wide.tsv"))
per_marker <- fread(file.path(OUT_DIR, "brain_origin_per_marker.tsv"))
meta <- as.data.table(readRDS(file.path(OUT_DIR, "meta.rds")))

# Python output is metadata-free (sample_map was not provided on cluster);
# join with local meta to get timepoint/subtype/FRAC/patient.
meta_keep <- meta[, .(sample, timepoint, subtype, FRAC, TOTAL_COV, patient)]
wide <- merge(wide_raw, meta_keep, by = "sample", all.x = TRUE)

wide[, SUBTYPE := subtype]
wide[, is_mb   := SUBTYPE %in% MB_SUBTYPES]

score_cols <- grep("^score_", names(wide), value = TRUE)
cat(sprintf("Score columns: %s\n", paste(score_cols, collapse = ", ")))
cat(sprintf("Samples: %d  |  MB: %d\n", nrow(wide),
            sum(wide$is_mb, na.rm = TRUE)))

# ── Coverage QC ──────────────────────────────────────────────────────────────
# Flag samples with too few reads at marker loci (< MIN_READS markers with data)
MIN_READS_PER_MARKER <- 10
marker_coverage <- per_marker[, .(
  n_markers_ok = sum(total_end_count >= MIN_READS_PER_MARKER, na.rm = TRUE)
), by = sample]
low_cov <- marker_coverage[n_markers_ok < 5, sample]
if (length(low_cov) > 0) {
  cat(sprintf("WARNING: %d samples have <5 markers with >=%d reads - scores unreliable; flagged but not removed.\n",
              length(low_cov), MIN_READS_PER_MARKER))
}
wide[, low_marker_cov := sample %in% low_cov]

# ── Mixed-effects model: treatment effect on each cell-type score ─────────────
mb_primary <- wide[is_mb == TRUE &
                   timepoint %in% TIMEPOINTS_PRIMARY &
                   !is.na(patient)]
mb_primary[, timepoint := factor(timepoint,
                                  levels = c("baseline", "mid-chemo", "post-rt"))]

lmm_rows <- list()
for (sc in score_cols) {
  dt <- mb_primary[!is.na(get(sc)) & !is.na(FRAC)]
  if (nrow(dt) < 20) next
  tryCatch({
    fit <- lmer(as.formula(sprintf(
      "%s ~ timepoint + FRAC + TOTAL_COV + (1|patient)", sc)),
      data = dt, REML = FALSE)
    cf  <- coef(summary(fit))
    for (tp in c("timepointmid-chemo", "timepointpost-rt")) {
      if (tp %in% rownames(cf)) {
        lmm_rows[[length(lmm_rows) + 1]] <- data.table(
          score     = sc,
          contrast  = sub("timepoint", "", tp),
          estimate  = cf[tp, "Estimate"],
          se        = cf[tp, "Std. Error"],
          p         = cf[tp, "Pr(>|t|)"]
        )
      }
    }
  }, error = function(e) {
    message(sprintf("LMM failed for %s: %s", sc, e$message))
  })
}
lmm_dt <- if (length(lmm_rows) > 0) rbindlist(lmm_rows) else data.table()
if (nrow(lmm_dt) > 0) {
  lmm_dt[, q := p.adjust(p, method = "BH")]
  cat("\nLMM results (brain origin scores ~ timepoint + FRAC + TOTAL_COV + (1|patient)):\n")
  print(lmm_dt[order(p)])
}

# ── Within-patient sign tests ─────────────────────────────────────────────────
sign_test_one <- function(deltas) {
  n <- length(deltas)
  if (n < 3) return(list(n = n, pos = NA, neg = NA, p = NA, median = NA))
  pos <- sum(deltas > 0); neg <- sum(deltas < 0)
  bt  <- if (pos + neg > 0) binom.test(max(pos, neg), pos + neg, 0.5) else NULL
  list(n = n, pos = pos, neg = neg,
       p      = if (!is.null(bt)) bt$p.value else NA,
       median = median(deltas))
}

sign_rows <- list()
for (sc in score_cols) {
  for (tp in c("mid-chemo", "post-rt")) {
    sub <- mb_primary[timepoint %in% c("baseline", tp) & !is.na(get(sc))]
    d <- sub[, {
      b <- mean(get(sc)[timepoint == "baseline"], na.rm = TRUE)
      t <- mean(get(sc)[timepoint == tp],         na.rm = TRUE)
      list(delta = t - b)
    }, by = patient][!is.nan(delta) & !is.na(delta)]

    st <- sign_test_one(d$delta)
    sign_rows[[length(sign_rows) + 1]] <- data.table(
      score = sc, contrast = tp,
      n_patients = st$n, n_pos = st$pos, n_neg = st$neg,
      median_delta = st$median, p_sign = st$p)
  }
}
sign_dt <- if (length(sign_rows) > 0) rbindlist(sign_rows) else data.table()
if (nrow(sign_dt) > 0) {
  cat("\nWithin-patient sign tests (MB, paired baseline vs treatment):\n")
  print(sign_dt[order(p_sign)])
  fwrite(sign_dt, file.path(OUT_DIR, "brain_origin_signtest.tsv"), sep = "\t")
}

# ── Figures ───────────────────────────────────────────────────────────────────
theme_set(theme_bw(base_size = 11))

# 1. Boxplot: cell-type scores by timepoint (MB only)
long_scores <- melt(mb_primary,
                    id.vars    = c("sample", "timepoint", "SUBTYPE", "patient"),
                    measure.vars = score_cols,
                    variable.name = "cell_type",
                    value.name    = "score")
long_scores[, cell_type := gsub("score_", "", cell_type)]
long_scores[, timepoint := factor(timepoint, levels = TIMEPOINTS_PRIMARY)]

p1 <- ggplot(long_scores[!is.na(score)],
             aes(x = timepoint, y = score, fill = timepoint)) +
  geom_boxplot(outlier.size = 0.8, alpha = 0.7) +
  facet_wrap(~cell_type, scales = "free_y") +
  scale_fill_manual(values = c(baseline  = "#4575b4",
                                "mid-chemo" = "#d73027",
                                "post-rt"   = "#f46d43")) +
  labs(title = "Brain-cell CpG-end fractions by treatment timepoint (MB)",
       x = NULL, y = "CpG-end fraction (indirect methylation proxy)",
       fill = "Timepoint") +
  theme(legend.position = "bottom")
ggsave(file.path(FIG_DIR, "brain_origin_boxplot.pdf"), p1,
       width = 10, height = 6)

# 2. Per-marker CpG fraction (quality check — individual marker spread)
# per_marker is also metadata-free; join timepoint from wide.
per_marker_mb <- merge(per_marker,
                       wide[, .(sample, timepoint)],
                       by = "sample")
per_marker_mb <- per_marker_mb[sample %in% mb_primary$sample &
                                timepoint %in% TIMEPOINTS_PRIMARY]
p2 <- ggplot(per_marker_mb[!is.na(cpg_frac) & total_end_count >= MIN_READS_PER_MARKER],
             aes(x = marker, y = cpg_frac, colour = timepoint)) +
  geom_boxplot(position = position_dodge(0.8), outlier.size = 0.6) +
  facet_wrap(~cell_type, scales = "free") +
  scale_colour_manual(values = c(baseline  = "#4575b4",
                                  "mid-chemo" = "#d73027",
                                  "post-rt"   = "#f46d43")) +
  labs(title = "Per-marker CpG-end fraction (MB, primary timepoints)",
       x = "Marker", y = "CpG-end fraction", colour = NULL) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "top")
ggsave(file.path(FIG_DIR, "brain_origin_per_marker.pdf"), p2,
       width = 12, height = 6)

# 3. Total brain score over surveillance (off-treatment samples)
# Surveillance plot needs MF (months from therapy); add it from meta if not joined
if (!("MF" %in% names(wide))) {
  wide <- merge(wide, meta[, .(sample, MF)], by = "sample", all.x = TRUE)
}
surv <- wide[is_mb == TRUE & !timepoint %in% TIMEPOINTS_PRIMARY & !is.na(MF)]
if ("MF" %in% names(wide) && nrow(surv) > 10 && "score_brain_total" %in% names(wide)) {
  p3 <- ggplot(wide[is_mb == TRUE & !is.na(MF) & !is.na(score_brain_total)],
               aes(x = MF, y = score_brain_total,
                   colour = timepoint %in% TIMEPOINTS_PRIMARY)) +
    geom_point(alpha = 0.6) +
    geom_smooth(method = "lm", se = TRUE) +
    labs(title = "Total brain CpG score vs months from treatment",
         x = "Months from end of therapy (MF)", y = "score_brain_total",
         colour = "Primary timepoint") +
    theme(legend.position = "bottom")
  ggsave(file.path(FIG_DIR, "brain_origin_surveillance.pdf"), p3,
         width = 7, height = 5)
}

cat("\nFigures written to", FIG_DIR, "\n")
cat("Done.\n")
