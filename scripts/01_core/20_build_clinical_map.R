#!/usr/bin/env Rscript
# Build an auditable sample-level bridge between the molecular metadata and
# reviewed.csv. Automatic ordinal matching is used only when a patient's
# molecular and reviewed series have identical lengths. Known discrepancies are
# handled conservatively and every unmatched row is written to an issues file.

suppressPackageStartupMessages(library(data.table))

OUT_DIR <- "data"
dir.create(OUT_DIR, showWarnings = FALSE)

meta <- as.data.table(readRDS(file.path(OUT_DIR, "meta.rds")))
clin <- fread("data/reviewed.csv", na.strings = c("", "NA"))
clin[, clinical_row_id := .I]
setnames(clin, "sjID", "patient")

# SJMB03 sequence (Gajjar et al. JCO 2021; Liu et al. Cancer Cell 2021): post-operative
# baseline -> craniospinal irradiation (post-rt) -> two cycles of high-dose chemotherapy
# (mid-chemo) -> end of therapy -> off-therapy surveillance. Library IDs follow the same
# order (post-rt precedes mid-chemo in 49/50 patients), and this order reproduces the
# published MRD positivity counts at each on-treatment timepoint.
phase_order <- c(
  "baseline" = 1L, "post-rt" = 2L, "mid-chemo" = 3L, "end-tx" = 4L,
  "3m off" = 5L, "6m off" = 6L, "9m off" = 7L, "12m off" = 8L,
  "15m off" = 9L, "18m off" = 10L, "21m off" = 11L, "27m off" = 12L
)

mol <- meta[patient %in% clin$patient & !is.na(timepoint)]
mol[, molecular_order := unname(phase_order[timepoint])]
if (mol[is.na(molecular_order), .N] > 0L) {
  stop("Unrecognized molecular timepoint(s): ",
       paste(unique(mol[is.na(molecular_order), timepoint]), collapse = ", "))
}

counts <- merge(
  mol[, .(n_molecular = .N), by = patient],
  clin[, .(n_clinical = .N), by = patient],
  by = "patient", all = TRUE
)

# Exact-length series: ordinal matching is well determined by the reviewed
# chronology and the molecular phase order.
exact_patients <- counts[n_molecular == n_clinical & !is.na(n_molecular), patient]
mol_exact <- copy(mol[patient %in% exact_patients])
setorder(mol_exact, patient, molecular_order, sample)
mol_exact[, series_index := seq_len(.N), by = patient]
clin_exact <- copy(clin[patient %in% exact_patients])
setorder(clin_exact, patient, timepoint, time_years_approx)
clin_exact[, series_index := seq_len(.N), by = patient]

mapped_exact <- merge(
  mol_exact,
  clin_exact,
  by = c("patient", "series_index"), suffixes = c("_molecular", "_clinical")
)
mapped_exact[, `:=`(
  mapping_method = "equal-length ordinal",
  mapping_status = "mapped"
)]

# Conservative manual rules for the four unequal series discovered during the
# audit. Only unambiguous rows are mapped. Ambiguous rows remain explicitly
# unmatched instead of being silently forced together.
manual_pairs <- data.table(
  patient = c("PT136", "PT136",
              rep("PT096", 5L),
              "PT130"),
  molecular_timepoint = c("baseline", "post-rt",
                          "baseline", "post-rt", "3m off", "9m off", "15m off",
                          "baseline"),
  clinical_timepoint = c(1L, 2L, 1L, 2L, 3L, 4L, 5L, 1L),
  mapping_method = c(rep("manual-unambiguous", 7L), "manual-baseline-only")
)

mapped_manual <- merge(
  manual_pairs,
  mol,
  by.x = c("patient", "molecular_timepoint"),
  by.y = c("patient", "timepoint"),
  all.x = TRUE
)
mapped_manual <- merge(
  mapped_manual,
  clin,
  by.x = c("patient", "clinical_timepoint"),
  by.y = c("patient", "timepoint"),
  all.x = TRUE,
  suffixes = c("_molecular", "_clinical")
)
mapped_manual[, `:=`(series_index = clinical_timepoint, mapping_status = "mapped")]

# Harmonize the two mapped tables to a stable, manuscript-facing schema.
to_schema <- function(x) {
  # Merge suffixes differ slightly between automatic and manual paths.
  get_first <- function(candidates) {
    hit <- candidates[candidates %in% names(x)][1L]
    if (is.na(hit)) rep(NA, nrow(x)) else x[[hit]]
  }
  data.table(
    sample = get_first(c("sample", "sample_molecular")),
    patient = x$patient,
    molecular_timepoint = get_first(c("timepoint_molecular", "molecular_timepoint")),
    subtype = get_first(c("subtype", "subtype_molecular")),
    FRAC = as.numeric(get_first(c("FRAC", "FRAC_molecular"))),
    TOTAL_COV = as.numeric(get_first(c("TOTAL_COV", "TOTAL_COV_molecular"))),
    clinical_row_id = as.integer(get_first("clinical_row_id")),
    clinical_timepoint = as.integer(get_first(c("timepoint_clinical", "clinical_timepoint"))),
    time_years_approx = as.numeric(get_first("time_years_approx")),
    panel = get_first("panel"),
    clinical_subgroup = get_first("subgroup"),
    MRD = get_first("MRD"),
    MRI_Cytology = get_first("MRI_Cytology"),
    Progression = as.logical(get_first("Progression")),
    chosen_source = get_first("chosen_source"),
    mapping_method = x$mapping_method,
    mapping_status = x$mapping_status
  )
}

mapped <- rbindlist(list(to_schema(mapped_exact), to_schema(mapped_manual)),
                    use.names = TRUE, fill = TRUE)
setorder(mapped, patient, clinical_timepoint)

if (anyDuplicated(mapped$sample)) stop("A molecular sample was mapped more than once.")
if (anyDuplicated(mapped$clinical_row_id)) stop("A clinical row was mapped more than once.")
if (mapped[is.na(sample) | is.na(clinical_row_id), .N] > 0L) {
  stop("A declared manual mapping did not resolve to both source tables.")
}

unmapped_molecular <- mol[!sample %in% mapped$sample,
  .(issue_type = "unmapped_molecular", patient, sample,
    molecular_timepoint = timepoint, clinical_row_id = NA_integer_,
    clinical_timepoint = NA_integer_, detail = "No defensible reviewed-row match")]
unmapped_clinical <- clin[!clinical_row_id %in% mapped$clinical_row_id,
  .(issue_type = "unmapped_clinical", patient, sample = NA_character_,
    molecular_timepoint = NA_character_, clinical_row_id,
    clinical_timepoint = timepoint,
    detail = "No defensible molecular-sample match")]
issues <- rbindlist(list(unmapped_molecular, unmapped_clinical), fill = TRUE)
setorder(issues, patient, issue_type, clinical_timepoint, molecular_timepoint)

fwrite(mapped, file.path(OUT_DIR, "clinical_sample_map.tsv"), sep = "\t")
fwrite(issues, file.path(OUT_DIR, "clinical_sample_map_issues.tsv"), sep = "\t")

cat(sprintf("Mapped %d molecular samples from %d patients.\n",
            nrow(mapped), uniqueN(mapped$patient)))
cat(sprintf("Mapped progression observations: %d patients.\n",
            uniqueN(mapped[Progression == TRUE, patient])))
cat(sprintf("Unmapped molecular rows: %d; unmapped clinical rows: %d.\n",
            nrow(unmapped_molecular), nrow(unmapped_clinical)))
cat("Known unequal series:\n")
print(counts[is.na(n_molecular) | is.na(n_clinical) | n_molecular != n_clinical])
