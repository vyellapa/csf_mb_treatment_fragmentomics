#!/usr/bin/env Rscript
# 60_cpg_gc_adjusted.R
#
# Is the fall in CpG-containing end motifs explained by GC content?
# Run from the repository root, after 50_per_motif_treatment_effects.R.
#
# CpG-containing motifs (CG anywhere in the 4-mer, 47 of 256) necessarily carry at least two
# G/C bases, so a generic GC bias would also make them fall. Per timepoint, the per-motif
# mixed-model effect (CLR) is regressed on a CpG indicator with GC count (0-4) as a factor,
# so CpG motifs are compared only with motifs of the same GC count. Among motifs without CpG,
# the effect is regressed on GC count to show how much GC content alone explains.
#
# Inputs:  data/per_motif_treatment_effects.tsv
# Outputs: data/cpg_gc_adjusted.tsv   one row per timepoint and model

suppressPackageStartupMessages(library(data.table))

OUT_DIR <- "data"
d <- fread(file.path(OUT_DIR, "per_motif_treatment_effects.tsv"))
d[, cpg := as.integer(grepl("CG", motif))]
d[, gc := nchar(gsub("[AT]", "", motif))]

out <- rbindlist(lapply(c(postrt = "postrt", mid = "mid"), function(tp) {
  y <- paste0(tp, "_lmm_clr")
  m <- summary(lm(get(y) ~ cpg + factor(gc), d))
  n <- summary(lm(get(y) ~ gc, d[cpg == 0]))
  rep <- table(factor(d$replicated, c("down", "no", "up")), d$cpg)
  rbind(
    data.table(timepoint = tp, model = "CpG vs non-CpG, GC count fixed", n_motifs = nrow(d),
               term = "cpg", estimate = coef(m)["cpg", 1], se = coef(m)["cpg", 2],
               p = coef(m)["cpg", 4], r2 = m$r.squared),
    data.table(timepoint = tp, model = "non-CpG motifs, effect on GC count", n_motifs = sum(d$cpg == 0),
               term = "gc", estimate = coef(n)["gc", 1], se = coef(n)["gc", 2],
               p = coef(n)["gc", 4], r2 = n$r.squared),
    data.table(timepoint = "both", model = c("replicated calls, CpG", "replicated calls, non-CpG"),
               n_motifs = c(sum(d$cpg == 1), sum(d$cpg == 0)), term = "down/up",
               estimate = NA_real_, se = NA_real_, p = NA_real_, r2 = NA_real_,
               n_down = rep["down", c("1", "0")], n_up = rep["up", c("1", "0")]),
    fill = TRUE)
}), fill = TRUE)
out <- unique(out)
fwrite(out, file.path(OUT_DIR, "cpg_gc_adjusted.tsv"), sep = "\t")
print(out)
