#!/bin/bash
# Step 06: CpG-end fractions within +/-2 kb of the ten brain-specific methylation marker loci.
#   sbatch 06_brain_origin.sbatch
#SBATCH --job-name=ex06_brain
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=logs/ex06_%j.log
set -euo pipefail
source "${EXTRACTION_DIR:-${SLURM_SUBMIT_DIR}}/config.sh"
activate_env "${FRAGLE_ENV}"

mkdir -p "${WORK}/brain_origin"
python3 -u "${PKG}/scripts/00_extraction/13_brain_origin.py" \
    --bam_dir "${BAM_DIR}" \
    --ref "${REF}" \
    --out_dir "${WORK}/brain_origin" \
    --window 2000
