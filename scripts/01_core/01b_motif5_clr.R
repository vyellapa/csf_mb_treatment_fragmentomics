#!/usr/bin/env Rscript
# 01b_motif5_clr.R
#
# Centred-log-ratio table of the genome-wide 5' motif frequencies, read by
# 51_motif_replication_robustness.py, 58_nuclease_signature_comparison.py and
# make_figures.py. Pseudocount 1e-9 reproduces the table those scripts were run
# on; the smallest motif frequency in any library is 6.4e-5, so the choice of a
# fixed pseudocount at or below 1e-8 changes no value by more than 1.4e-4.
#
# Input:  data/motif5_mat.rds
# Output: data/motif5_clr.tsv

suppressPackageStartupMessages(library(data.table))

OUT_DIR <- "data"

m5 <- readRDS(file.path(OUT_DIR, "motif5_mat.rds"))
freq <- m5 / rowSums(m5)
log_freq <- log(freq + 1e-9)
clr <- log_freq - rowMeans(log_freq)

out <- data.table(sample = rownames(clr), clr)
fwrite(out, file.path(OUT_DIR, "motif5_clr.tsv"), sep = "\t")
cat(sprintf("Wrote %s: %d samples x %d motifs\n",
            file.path(OUT_DIR, "motif5_clr.tsv"), nrow(clr), ncol(clr)))
