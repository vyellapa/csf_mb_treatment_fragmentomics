#!/bin/bash
# Step 03: per-fragment motif x pre-break x length table, one BAM per array task.
# Runs run_4mer_extended_2026-03-31.sh, the version that wrote the tables behind the
# length-stratified analysis (properly paired read 1, MAPQ >= 60, no soft clipping, no
# supplementary alignments, no length filter, no deduplication). That script hard-codes
# the cluster reference path, so a copy with only the REF line replaced is run here.
#   sbatch --array=1-$(wc -l < $WORK/bam_list.txt) 03_4mer_extended.sbatch
#SBATCH --job-name=ex03_4mer
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --output=logs/ex03_%A_%a.log
set -euo pipefail
source "${EXTRACTION_DIR:-${SLURM_SUBMIT_DIR}}/config.sh"

BAM=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${BAM_LIST}")
[[ -n "${BAM}" ]] || { echo "ERROR: no BAM for task ${SLURM_ARRAY_TASK_ID}" >&2; exit 1; }
NAME=$(basename "${BAM}" .bam)

OUT="${WORK}/motifs_4mer"
mkdir -p "${OUT}"
cd "${OUT}"   # the script writes its temporary and final files to the working directory

SRC="${PKG}/scripts/00_extraction/run_4mer_extended_2026-03-31.sh"
RUN="${OUT}/.run_4mer_extended_${NAME}.sh"
sed "s|^REF=.*|REF=\"${REF}\"|" "${SRC}" > "${RUN}"
bash "${RUN}" "${BAM}"
rm -f "${RUN}"
gzip -f "${NAME}_4mer_extended_final.txt"
