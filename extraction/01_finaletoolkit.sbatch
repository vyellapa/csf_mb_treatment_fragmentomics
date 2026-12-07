#!/bin/bash
# Step 01: FinaleToolkit end motifs, one BAM per array task.
# Genome-wide 5' 4-mer frequencies (k = 4, MAPQ >= 20, single-strand mode, no deduplication)
# are the primary motif table. NOTE (2026-10-01): FinaleToolkit v0.12.0 does not act on the
# -min/-max length bounds, and -B counts only fragments whose read 1 maps forward, taking the
# reference 4-mer at the fragment start; the output file holds frequencies, not counts; the 500-kb per-bin tables feed the regional analysis (script 47).
#   sbatch --array=1-$(wc -l < $WORK/bam_list.txt) 01_finaletoolkit.sbatch
#SBATCH --job-name=ex01_finale
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --output=logs/ex01_%A_%a.log
set -euo pipefail
source "${EXTRACTION_DIR:-${SLURM_SUBMIT_DIR}}/config.sh"
activate_env "${FINALE_ENV}"

BAM=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${BAM_LIST}")
[[ -n "${BAM}" ]] || { echo "ERROR: no BAM for task ${SLURM_ARRAY_TASK_ID}" >&2; exit 1; }

mkdir -p "${WORK}/rmds_out"
cd "${WORK}"
# The script's defaults are the settings used: KMER=4 FRAG_MIN=50 FRAG_MAX=500 MIN_MAPQ=20.
REF="${REF}" OUTDIR="${WORK}/rmds_out" BINS_BED="${WORK}/bins_500kb_autosomes.bed" \
    bash "${PKG}/scripts/00_extraction/cfdna_rmds_slurm.sh" "${BAM}"
