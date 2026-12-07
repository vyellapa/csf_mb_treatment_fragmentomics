#!/bin/bash
# Step 05: 1-bp fragment-length histograms (properly paired read 1, not duplicate-flagged,
# MAPQ >= 30, 50-500 bp). Ten tasks, each taking every tenth BAM; step 07 aggregates.
#   sbatch --array=0-9 05_fraglen.sbatch
#SBATCH --job-name=ex05_fraglen
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=08:00:00
#SBATCH --output=logs/ex05_%A_%a.log
set -euo pipefail
source "${EXTRACTION_DIR:-${SLURM_SUBMIT_DIR}}/config.sh"
activate_env "${FINALE_ENV}"

mkdir -p "${WORK}/fraglen"
python3 -u "${PKG}/scripts/00_extraction/14_fraglen.py" \
    --bam_dir "${BAM_DIR}" \
    --out_dir "${WORK}/fraglen" \
    --chunk_idx "${SLURM_ARRAY_TASK_ID}" \
    --n_chunks 10 \
    --min_mapq 30 \
    --min_len 50 \
    --max_len 500
