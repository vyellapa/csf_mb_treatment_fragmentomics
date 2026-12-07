#!/bin/bash
# Step 02: coordinate-level fragment ends, then compaction with coordinate deduplication.
# extract_cfdna_breaks_locked.sh keeps properly paired read 1, MAPQ >= 60, no soft or hard
# clipping, no secondary/supplementary/QC-fail/duplicate-flagged alignments, 80-500 bp.
# compact_break_sites.py writes compact_break_motifs.tsv.gz (raw and deduplicated counts).
# Runs on one node; the manuscript run used 56 concurrent BAMs on a 64-core node.
#   sbatch 02_break_sites.sbatch
#SBATCH --job-name=ex02_breaks
#SBATCH --nodes=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=480G
#SBATCH --time=48:00:00
#SBATCH --output=logs/ex02_%j.log
set -euo pipefail
source "${EXTRACTION_DIR:-${SLURM_SUBMIT_DIR}}/config.sh"
activate_env "${FINALE_ENV}"

export LOCAL_SCRATCH="${LOCAL_SCRATCH:-${WORK}/tmp_breaks}"
bash "${PKG}/scripts/00_extraction/run_extract_64core.sh" \
    "${BAM_LIST}" "${REF}" "${WORK}/cfdna_breaks_locked" "${BREAK_JOBS}"

python3 "${PKG}/scripts/00_extraction/compact_break_sites.py" \
    "${WORK}/cfdna_breaks_locked" "${WORK}/cfdna_breaks_compact" --jobs 48
