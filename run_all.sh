#!/usr/bin/env bash
# Rerun every analysis from the assembled motif matrices onward, then the figures.
# Run from the repository root. Every script reads and writes data/; figures go to figures/.
# The NMF step (03) takes the longest; set SKIP_NMF=1 to keep the NMF tables in data/.
set -euo pipefail
cd "$(dirname "$0")"
PY=${PYTHON:-python3}
R() { echo "== $1"; Rscript "scripts/$1"; }
P() { echo "== $1"; "$PY" "scripts/$1"; }

R 01_core/01b_motif5_clr.R
R 01_core/20_build_clinical_map.R
if [[ "${SKIP_NMF:-0}" != 1 ]]; then
  R 01_core/03_nmf.R
  NMF_K=3 Rscript scripts/01_core/03_nmf.R
  NMF_K=7 Rscript scripts/01_core/03_nmf.R
fi
R 01_core/23_nmf_patient_effects.R

R 02_validation/21_crossfit_global_motif.R
R 02_validation/52_locked_score_metrics.R
R 02_validation/49_host_origin_consolidation.R
R 02_validation/55_nonmb_rescore.R
R 02_validation/59_score_nmf_correspondence.R
R 02_validation/53_surgery_interval.R
R 02_validation/61_duplicate_fraction_models.R
R 02_validation/56_duplicate_adjusted_motifs.R
R 02_validation/34_length_controlled_motif.R
R 02_validation/42_deduplicated_motif_reproduction.R
R 02_validation/54_crossfit_duplicate_covariate.R
R 02_validation/36_leave_one_panel_out.R
R 02_validation/50_per_motif_treatment_effects.R
R 02_validation/60_cpg_gc_adjusted.R
P 02_validation/58_nuclease_signature_comparison.py
P 02_validation/51_motif_replication_robustness.py
P 02_validation/62_window_comparison.py

R 01_core/13_brain_origin_analysis.R
R 01_core/14_fraglen_analysis.R

P 03_size/28_size_decov_pivot.py
P 03_size/29_size_decov_locked.py
R 03_size/30_size_decov_locked_analysis.R
P 03_size/31_size_paired_pattern.py

P make_figures.py
