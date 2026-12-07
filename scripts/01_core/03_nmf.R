#!/usr/bin/env Rscript
# 03_nmf.R
#
# De novo non-negative matrix factorisation (NMF) of CSF 5' 4-mer end-motif profiles.
# Run from the repository root.
#
# Follows the F-profile approach of Zhou et al. (PNAS 2023) and our earlier CSF analysis of
# the same cohort (Markowitz et al., npj Precis Oncol 2025): the 256-motif frequency profile of
# each library is factorised as V (256 x n) ~ W (256 x K) H (K x n). Columns of W are
# CSF-derived end-motif profiles ("F-profiles"); columns of H, rescaled to sum to one, are
# each library's profile contributions. Profiles are learned here from CSF rather than
# taken from Zhou et al., because their mouse-plasma profiles reconstruct CSF poorly
# (reported below). Zhou's profiles are used only to annotate the CSF profiles.
#
# The factorisation is unsupervised: timepoint, tumour fraction and all other covariates
# are used only afterwards, in 23_nmf_patient_effects.R.
#
# Algorithm: Kullback-Leibler NMF (Brunet et al. PNAS 2004; NMF package), the same algorithm
# MutationalPatterns::extract_signatures used in the earlier paper.
#
# Inputs:  data/motif5_mat.rds, data/meta.rds, data/zhou2023_fprofiles.tsv
#          (Zhou et al. 2023, SI Appendix Table S1: 256-motif frequencies of F-profiles I-VI)
# Outputs: data/nmf_rank_survey.tsv        rank 2-10 metrics (200 runs per rank), observed and randomised data
#          data/nmf_rank_choice.tsv        rank selected by the stability and residual criteria
#          data/nmf_rank_survey_fits.rds   best-of-nrun W and H at each surveyed rank
#          data/nmf_model.rds              final fit at the rank chosen by the stability criterion
#          data/nmf_profiles.tsv           W, each profile scaled to sum to one
#          data/nmf_contributions.tsv      per-library relative contributions (H)
#          data/nmf_profile_annotation.tsv terminal-base composition, top motifs, cosine to Zhou
#          data/nmf_zhou_reference_fit.tsv fit of Zhou's published profiles to CSF (reference)
#          data/nmf_bootstrap_stability.tsv patient-resampling reproducibility of each profile
# NMF_K=<k> Rscript ... refits at a fixed rank and writes data/nmf_k<k>_* instead (the
# rank-3 and rank-7 sensitivity fits). NMF_SURVEY_ONLY=1 stops after the rank survey.

suppressPackageStartupMessages({
  library(data.table)
  library(NMF)
  library(parallel)
  library(quadprog)
  library(clue)
})

OUT_DIR <- "data"
MB  <- c("SHH", "G3", "G4", "WNT")
TPS <- c("baseline", "mid-chemo", "post-rt")
RANKS      <- 2:10
NRUN_RANK  <- as.integer(Sys.getenv("NMF_NRUN_RANK", "200"))  # runs per rank in the survey (50-run survey kept as nmf_rank_survey_nrun50.tsv for the run-count check)
NRUN_FINAL <- 200     # runs for the final fit, as in the earlier paper
K_OVERRIDE <- as.integer(Sys.getenv("NMF_K", "0"))  # >0 forces a rank (sensitivity runs only)
N_BOOT     <- 200L
NRUN_BOOT  <- 10L
SEED       <- 20260926L
CORES      <- max(1L, detectCores() - 1L)

# ----- data: the MB primary-timepoint libraries of 50_per_motif_treatment_effects.R -------
meta <- as.data.table(readRDS(file.path(OUT_DIR, "meta.rds")))
m5   <- readRDS(file.path(OUT_DIR, "motif5_mat.rds"))
meta <- meta[subtype %in% MB & timepoint %in% TPS & !is.na(FRAC) & !is.na(TOTAL_COV) &
             !is.na(patient) & sample %in% rownames(m5)]
V <- t(m5[meta$sample, , drop = FALSE])
V <- sweep(V, 2, colSums(V), "/")                 # motifs x libraries, columns sum to one
stopifnot(all(V > 0))
cat(sprintf("Libraries %d, patients %d, motifs %d\n", ncol(V), uniqueN(meta$patient), nrow(V)))

cosine <- function(a, b) sum(a * b) / sqrt(sum(a * a) * sum(b * b))
cos_mat <- function(A, B) {                         # columns of A vs columns of B
  An <- sweep(A, 2, sqrt(colSums(A^2)), "/"); Bn <- sweep(B, 2, sqrt(colSums(B^2)), "/")
  crossprod(An, Bn)
}
scale_fit <- function(W, H) {                       # profiles sum to one; contributions sum to one
  s <- colSums(W)
  W <- sweep(W, 2, s, "/"); H <- sweep(H, 1, s, "*")
  list(W = W, H = sweep(H, 2, colSums(H), "/"), H_abs = H)
}
# Constrained least squares: x ~ F p, p >= 0, sum(p) = 1 (Zhou et al. deconvolution)
deconvolve <- function(Fm, X) {
  K <- ncol(Fm); D <- crossprod(Fm); A <- cbind(rep(1, K), diag(K))
  P <- apply(X, 2, function(x) solve.QP(D, crossprod(Fm, x), A, c(1, rep(0, K)), meq = 1)$solution)
  P[P < 0] <- 0
  sweep(P, 2, colSums(P), "/")
}

# ----- reference: how well do Zhou's mouse-plasma F-profiles describe CSF? ----------------
Z <- fread(file.path(OUT_DIR, "zhou2023_fprofiles.tsv"))
Zm <- as.matrix(Z[, -1]); rownames(Zm) <- Z$motif
Zm <- Zm[rownames(V), ]; Zm <- sweep(Zm, 2, colSums(Zm), "/")
Pz <- deconvolve(Zm, V); Rz <- Zm %*% Pz
between_ss <- sum((V - rowMeans(V))^2)
zref <- data.table(
  profiles = "Zhou 2023 F-profiles I-VI (mouse plasma/urine)",
  median_cosine_recon = median(sapply(seq_len(ncol(V)), function(j) cosine(V[, j], Rz[, j]))),
  median_cosine_uniform = median(apply(V, 2, cosine, b = rep(1 / nrow(V), nrow(V)))),
  resid_ss_over_between_sample_ss = sum((V - Rz)^2) / between_ss)
cat("\nZhou reference fit:\n"); print(zref)

# ----- rank survey -----------------------------------------------------------------------
metrics_of <- function(fit, X) {
  s <- summary(fit, target = X)
  data.table(cophenetic = s[["cophenetic"]], dispersion = s[["dispersion"]],
             silhouette_consensus = s[["silhouette.consensus"]],
             rss = s[["rss"]], evar = s[["evar"]], niter_best = s[["niter"]])
}
survey_one <- function(k, X, seed) {
  fit <- nmf(X, k, "brunet", nrun = NRUN_RANK, seed = seed, .pbackend = "seq")
  list(metrics = metrics_of(fit, X), W = basis(fit), H = coef(fit))
}
survey_file <- file.path(OUT_DIR, "nmf_rank_survey.tsv")
if (K_OVERRIDE > 0L && file.exists(survey_file)) {
  rank_tab <- fread(survey_file)                     # fixed-rank sensitivity run: reuse survey
} else {
  set.seed(SEED)
  Vrand <- randomize(V)                              # permutes entries within each library
  jobs <- CJ(data = c("observed", "randomised"), rank = RANKS)
  cat(sprintf("\nRank survey: %d jobs x %d runs on %d cores\n", nrow(jobs), NRUN_RANK, CORES))
  survey <- mclapply(seq_len(nrow(jobs)), function(i) {
    X <- if (jobs$data[i] == "observed") V else Vrand
    survey_one(jobs$rank[i], X, SEED + jobs$rank[i])
  }, mc.cores = CORES, mc.preschedule = FALSE)
  rank_tab <- rbindlist(lapply(seq_len(nrow(jobs)), function(i) cbind(jobs[i], survey[[i]]$metrics)))
  rank_tab[, rss_drop := shift(rss) - rss, by = data]
  fwrite(rank_tab, survey_file, sep = "\t")
  obs <- which(jobs$data == "observed")
  saveRDS(setNames(lapply(obs, function(i) survey[[i]][c("W", "H")]), jobs$rank[obs]),
          file.path(OUT_DIR, "nmf_rank_survey_fits.rds"))
}
cat("\nRank survey:\n"); print(dcast(rank_tab, rank ~ data, value.var = c("cophenetic", "evar", "rss_drop")))
if (Sys.getenv("NMF_SURVEY_ONLY") == "1") quit(save = "no")

# Rank choice. Primary: stability. The first rank above 2 at which cophenetic correlation,
# dispersion and consensus silhouette are all local maxima (each higher than at the ranks
# either side). Rank 2 is excluded because consensus measures are near 1 there for any data.
# Reported alternative: the residual rule of Frigyesi & Hoglund (Cancer Inform 2008), the
# smallest rank k at which one more profile reduces the residual sum of squares less on the
# observed data than on the randomised data.
obs_tab <- rank_tab[data == "observed"][order(rank)]
local_max <- function(v) { n <- length(v); c(FALSE, v[2:(n - 1)] > v[1:(n - 2)] & v[2:(n - 1)] > v[3:n], FALSE) }
stab_peak <- with(obs_tab, local_max(cophenetic) & local_max(dispersion) & local_max(silhouette_consensus))
k_stability <- obs_tab[stab_peak & rank > 2, min(rank)]
rw <- dcast(rank_tab, rank ~ data, value.var = "rss_drop")
k_residual <- rw[!is.na(observed) & observed < randomised, min(rank)] - 1L
if (K_OVERRIDE == 0L) {
  fwrite(data.table(criterion = c("stability: first rank > 2 with local maxima of cophenetic, dispersion and silhouette (primary)",
                                  "residual reduction versus randomised data (Frigyesi & Hoglund 2008)"),
                    rank = c(k_stability, k_residual), runs_per_rank = NRUN_RANK),
         file.path(OUT_DIR, "nmf_rank_choice.tsv"), sep = "\t")
}
K_FINAL <- if (K_OVERRIDE > 0L) K_OVERRIDE else k_stability
cat(sprintf("\nRank by stability criterion: %d; by residual criterion: %d%s\n", k_stability, k_residual,
            if (K_OVERRIDE > 0L) sprintf(" (overridden: %d)", K_OVERRIDE) else ""))
OUT_PREFIX <- if (K_OVERRIDE > 0L) sprintf("nmf_k%d_", K_FINAL) else "nmf_"
out <- function(name) file.path(OUT_DIR, paste0(OUT_PREFIX, name))

# ----- final fit -------------------------------------------------------------------------
cat(sprintf("\nFinal fit at rank %d, %d runs\n", K_FINAL, NRUN_FINAL))
fit <- nmf(V, K_FINAL, "brunet", nrun = NRUN_FINAL, seed = SEED, .opt = sprintf("vp%d", CORES))
sf <- scale_fit(basis(fit), coef(fit))
# Order profiles by terminal-base character so labels are reproducible: C, T, A, G end,
# ties broken by overall weight.
end_share <- sapply(c("A", "C", "G", "T"), function(b) colSums(sf$W[substr(rownames(V), 1, 1) == b, , drop = FALSE]))
dominant <- factor(colnames(end_share)[max.col(end_share)], levels = c("C", "T", "A", "G"))
ord <- order(dominant, -rowMeans(sf$H))
sf$W <- sf$W[, ord, drop = FALSE]; sf$H <- sf$H[ord, , drop = FALSE]
labs <- sprintf("P%d", seq_len(K_FINAL))
colnames(sf$W) <- labs; rownames(sf$H) <- labs; colnames(sf$H) <- colnames(V)
end_share <- end_share[ord, , drop = FALSE]; rownames(end_share) <- labs

recon <- sf$W %*% (sf$H_abs[ord, , drop = FALSE])
fit_quality <- data.table(
  profiles = sprintf("CSF de novo NMF, rank %d", K_FINAL),
  median_cosine_recon = median(sapply(seq_len(ncol(V)), function(j) cosine(V[, j], recon[, j]))),
  median_cosine_uniform = zref$median_cosine_uniform,
  resid_ss_over_between_sample_ss = sum((V - recon)^2) / between_ss)
fwrite(rbind(zref, fit_quality), out("zhou_reference_fit.tsv"), sep = "\t")
cat("\nReconstruction:\n"); print(rbind(zref, fit_quality))

saveRDS(list(fit = fit, W = sf$W, H = sf$H, samples = colnames(V), K = K_FINAL, order = ord),
        out("model.rds"))
fwrite(data.table(motif = rownames(V), sf$W), out("profiles.tsv"), sep = "\t")
contrib <- data.table(sample = colnames(V), t(sf$H))
contrib <- merge(contrib, meta[, .(sample, patient, timepoint, subtype, FRAC, TOTAL_COV)],
                 by = "sample", sort = FALSE)
fwrite(contrib, out("contributions.tsv"), sep = "\t")

# ----- annotation --------------------------------------------------------------------------
cz <- cor(sf$W, Zm)       # Pearson: similarity of deviations from the mean motif frequency
two <- substr(rownames(V), 1, 2)
annot <- rbindlist(lapply(labs, function(p) {
  w <- sf$W[, p]; top <- names(sort(w, decreasing = TRUE))[1:8]
  # exclusivity-weighted top motifs: weight relative to the mean across profiles
  excl <- w / rowMeans(sf$W); topx <- names(sort(excl * w, decreasing = TRUE))[1:8]
  z <- cz[p, ]
  data.table(profile = p,
             mean_contribution = mean(sf$H[p, ]),
             A_end = end_share[p, "A"], C_end = end_share[p, "C"],
             G_end = end_share[p, "G"], T_end = end_share[p, "T"],
             CC_start = sum(w[two == "CC"]), TG_start = sum(w[two == "TG"]),
             CG_start = sum(w[two == "CG"]),
             top_motifs = paste(top, collapse = ","),
             distinctive_motifs = paste(topx, collapse = ","),
             closest_zhou = names(z)[which.max(z)], r_closest_zhou = max(z),
             t(setNames(as.numeric(z), paste0("r_", colnames(Zm)))),
             t(setNames(as.numeric(cos_mat(sf$W[, p, drop = FALSE], Zm)), paste0("cos_", colnames(Zm)))))
}))
fwrite(annot, out("profile_annotation.tsv"), sep = "\t")
cat("\nProfiles:\n"); print(annot[, .(profile, mean_contribution, A_end, C_end, G_end, T_end,
                                      closest_zhou, r_closest_zhou, distinctive_motifs)])

# ----- patient-resampling stability ---------------------------------------------------------
# Resample patients with replacement, refit, align profiles one-to-one to the final fit
# (Hungarian assignment on cosine similarity) and record the matched cosine.
cat(sprintf("\nBootstrap stability: %d patient resamples x %d runs\n", N_BOOT, NRUN_BOOT))
patients <- unique(meta$patient)
set.seed(SEED + 1L)
draws <- lapply(seq_len(N_BOOT), function(b) sample(patients, length(patients), replace = TRUE))
stab <- mclapply(seq_len(N_BOOT), function(b) {
  cols <- unlist(lapply(draws[[b]], function(p) which(meta$patient == p)))
  fb <- tryCatch(nmf(V[, cols], K_FINAL, "brunet", nrun = NRUN_BOOT, seed = SEED + 100L + b,
                     .pbackend = "seq"), error = function(e) NULL)
  if (is.null(fb)) return(rep(NA_real_, K_FINAL))
  cm <- cos_mat(sf$W, basis(fb))
  a <- solve_LSAP(cm, maximum = TRUE)
  cm[cbind(seq_len(K_FINAL), as.integer(a))]
}, mc.cores = CORES, mc.preschedule = FALSE)
stab <- do.call(rbind, stab); colnames(stab) <- labs
stab_dt <- data.table(profile = labs,
                      n_boot = colSums(!is.na(stab)),
                      median_cosine = apply(stab, 2, median, na.rm = TRUE),
                      q05 = apply(stab, 2, quantile, 0.05, na.rm = TRUE),
                      prop_above_0.90 = colMeans(stab > 0.90, na.rm = TRUE),
                      prop_above_0.95 = colMeans(stab > 0.95, na.rm = TRUE))
fwrite(stab_dt, out("bootstrap_stability.tsv"), sep = "\t")
cat("\nStability:\n"); print(stab_dt)
cat("\n=== NMF complete ===\n")
