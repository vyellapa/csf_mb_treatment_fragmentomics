#!/usr/bin/env Rscript
# 01_assemble.R
#
# Assemble per-sample rMDS bin files and global motif counts into matrices,
# join with sample metadata, and save as RDS for downstream analysis.
#
# Inputs:
#   sample_map.txt                                     (metadata)
#   rmds_out/<SAMPLE>_rmds_combined.tsv     (per-bin rmds_5p, rmds_3p, n_frags)
#   rmds_out/<SAMPLE>_global_motifs_5p.tsv  (genome-wide 4-mer 5' counts)
#   rmds_out/<SAMPLE>_global_motifs_3p.tsv  (genome-wide 4-mer 3' companion-end counts)
#   rmds_out/<SAMPLE>_summary.txt           (per-sample QC)
#
# Outputs (in rmds_analysis/):
#   meta.rds        : sample metadata frame, one row per sample
#   rmds5_mat.rds   : samples x bins numeric matrix (5' rMDS)
#   rmds3_mat.rds   : samples x bins numeric matrix (3' rMDS companion end)
#   nfrag_mat.rds   : samples x bins integer matrix (per-bin fragment count)
#   bins.rds        : bins index data.frame (chrom, start, end, bin_name)
#   motif5_mat.rds  : samples x 256 motif count matrix (5')
#   motif3_mat.rds  : samples x 256 motif count matrix (3')
#   sample_qc.rds   : per-sample QC summary (total frags, global MDS, etc.)

suppressPackageStartupMessages({
    library(data.table)
})

RMDS_DIR  <- "rmds_out"
META_FILE <- "data/sample_map.txt"
OUT_DIR <- "data"
dir.create(OUT_DIR, showWarnings = FALSE)

# ----- Load metadata ----------------------------------------------------------
meta_raw <- fread(META_FILE, sep = "\t", header = TRUE, na.strings = c("NA", ""))
# Some columns of interest: sample, timepoint, SJID (patient), SUBTYPE, FRAC, TOTAL_COV, MF.
# NOTE: `gender` holds the literal string "gender" for 528/534 rows and is unusable.
# Sex, where needed, comes from extra/stm/scripts/03a_infer_sex.R (data/sample_sex.tsv, now in extra/stm/data).
keep_cols <- intersect(c("sample","timepoint","SJID","SUBTYPE","FRAC","TOTAL_COV","gender","MF"),
                       names(meta_raw))
meta <- meta_raw[, ..keep_cols]
setnames(meta, c("SJID","SUBTYPE"), c("patient","subtype"))
meta[, FRAC      := suppressWarnings(as.numeric(FRAC))]
meta[, TOTAL_COV := suppressWarnings(as.numeric(TOTAL_COV))]
cat(sprintf("Loaded %d samples from %s\n", nrow(meta), META_FILE))

# ----- Find rmds_combined files ----------------------------------------------
files_combined <- list.files(RMDS_DIR, pattern = "_rmds_combined\\.tsv$",
                             full.names = TRUE)
samples_avail  <- sub("_rmds_combined\\.tsv$", "", basename(files_combined))
names(files_combined) <- samples_avail
cat(sprintf("Found %d rmds_combined.tsv files\n", length(samples_avail)))

# Keep only samples that have both metadata and an rmds file
meta <- meta[sample %in% samples_avail]
cat(sprintf("Samples with both metadata and rmds output: %d\n", nrow(meta)))

# ----- Read all rmds_combined files into a long data.table -------------------
cat("Reading per-bin rmds files...\n")
read_one <- function(s) {
    f <- files_combined[[s]]
    dt <- fread(f, sep = "\t", header = TRUE, na.strings = c("nan","NaN","NA",""))
    dt[, sample := s]
    dt
}
big <- rbindlist(lapply(meta$sample, read_one), use.names = TRUE)
cat(sprintf("Total bin-sample rows: %d\n", nrow(big)))

# ----- Define a stable bin index --------------------------------------------
big[, bin_id := paste(chrom, start, end, sep = ":")]
bins <- unique(big[, .(chrom, start, end, bin_name, bin_id)])
setorder(bins, chrom, start)
bin_levels <- bins$bin_id
cat(sprintf("Total unique bins: %d\n", nrow(bins)))

# Coerce sample and bin to factor with consistent levels for fast dcast
big[, sample := factor(sample, levels = meta$sample)]
big[, bin_id := factor(bin_id, levels = bin_levels)]

# ----- Cast to wide matrices ------------------------------------------------
to_matrix <- function(col) {
    w <- dcast(big, sample ~ bin_id, value.var = col, drop = FALSE)
    mat <- as.matrix(w[, -1])
    rownames(mat) <- as.character(w$sample)
    mat
}

cat("Casting to sample x bin matrices...\n")
rmds5 <- to_matrix("rmds_5p")
rmds3 <- to_matrix("rmds_3p")
nfrag <- to_matrix("n_frags")
storage.mode(nfrag) <- "integer"

stopifnot(identical(rownames(rmds5), rownames(rmds3)),
          identical(rownames(rmds5), rownames(nfrag)))

saveRDS(meta,  file.path(OUT_DIR, "meta.rds"))
saveRDS(rmds5, file.path(OUT_DIR, "rmds5_mat.rds"))
saveRDS(rmds3, file.path(OUT_DIR, "rmds3_mat.rds"))
saveRDS(nfrag, file.path(OUT_DIR, "nfrag_mat.rds"))
saveRDS(bins,  file.path(OUT_DIR, "bins.rds"))

# ----- Global motif counts (sample-level 256-motif vectors) -----------------
read_motifs <- function(s, suffix) {
    f <- file.path(RMDS_DIR, sprintf("%s_global_motifs_%s.tsv", s, suffix))
    if (!file.exists(f)) return(NULL)
    # FinaleToolkit end-motifs output: 2 cols, no header: motif, frequency
    dt <- fread(f, sep = "\t", header = FALSE, col.names = c("motif","freq"))
    dt[, sample := s]
    dt
}

cat("Reading global motif counts (5')...\n")
m5_list <- lapply(meta$sample, read_motifs, suffix = "5p")
m5_dt   <- rbindlist(m5_list[!sapply(m5_list, is.null)], use.names = TRUE)
motif_levels <- sort(unique(m5_dt$motif))
m5_dt[, motif  := factor(motif,  levels = motif_levels)]
m5_dt[, sample := factor(sample, levels = meta$sample)]
m5_mat <- as.matrix(dcast(m5_dt, sample ~ motif,
                          value.var = "freq", fill = 0, drop = FALSE)[, -1])
rownames(m5_mat) <- as.character(meta$sample)

cat("Reading global motif counts (3')...\n")
m3_list <- lapply(meta$sample, read_motifs, suffix = "3p")
m3_dt   <- rbindlist(m3_list[!sapply(m3_list, is.null)], use.names = TRUE)
m3_dt[, motif  := factor(motif,  levels = motif_levels)]
m3_dt[, sample := factor(sample, levels = meta$sample)]
m3_mat <- as.matrix(dcast(m3_dt, sample ~ motif,
                          value.var = "freq", fill = 0, drop = FALSE)[, -1])
rownames(m3_mat) <- as.character(meta$sample)

saveRDS(m5_mat, file.path(OUT_DIR, "motif5_mat.rds"))
saveRDS(m3_mat, file.path(OUT_DIR, "motif3_mat.rds"))

# ----- Sample QC from summary files -----------------------------------------
read_summary <- function(s) {
    f <- file.path(RMDS_DIR, sprintf("%s_summary.txt", s))
    if (!file.exists(f)) return(data.table(sample = s))
    lines <- readLines(f, warn = FALSE)
    kv <- do.call(rbind, strsplit(lines, "\t", fixed = TRUE))
    out <- as.data.table(t(setNames(kv[,2], kv[,1])))
    out[, sample := s]
    out
}
qc <- rbindlist(lapply(meta$sample, read_summary), use.names = TRUE, fill = TRUE)
num_cols <- intersect(c("n_bins","n_bins_with_frags","total_frags_in_bins",
                        "global_mds_5p","global_mds_3p"), names(qc))
qc[, (num_cols) := lapply(.SD, function(x) suppressWarnings(as.numeric(x))),
   .SDcols = num_cols]
saveRDS(qc, file.path(OUT_DIR, "sample_qc.rds"))

cat("\n=== Assembly complete ===\n")
cat(sprintf("  samples: %d\n", nrow(meta)))
cat(sprintf("  bins:    %d\n", nrow(bins)))
cat(sprintf("  motifs:  %d\n", length(motif_levels)))
cat(sprintf("Outputs in %s/\n", OUT_DIR))
