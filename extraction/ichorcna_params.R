#!/usr/bin/env Rscript
# Collect ichorCNA's tumour fraction, ploidy and sex from <sample>_500k/<sample>_Y.params.txt
# into one table with the column names of data/sample_map.txt (FRAC, PL, GEN).
#   Rscript ichorcna_params.R ALIGNED_DIR OUT_TSV

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("usage: Rscript ichorcna_params.R ALIGNED_DIR OUT_TSV")

files <- Sys.glob(file.path(args[1], "*_500k", "*_Y.params.txt"))
if (!length(files)) stop("no *_Y.params.txt files under ", args[1])

rows <- rbindlist(lapply(files, function(f) {
  x <- readLines(f)
  est <- strsplit(x[2], "\t", fixed = TRUE)[[1]]          # <id>  <tumour fraction>  <ploidy>
  gen <- grep("^Gender:", x, value = TRUE)
  data.table(
    sample = sub("_Y$", "", est[1]),
    FRAC = as.numeric(est[2]),
    PL = as.numeric(est[3]),
    GEN = if (length(gen)) trimws(sub("^Gender:", "", gen[1])) else NA_character_
  )
}))
fwrite(rows[order(sample)], args[2], sep = "\t")
cat(sprintf("Wrote %s: %d libraries\n", args[2], nrow(rows)))
