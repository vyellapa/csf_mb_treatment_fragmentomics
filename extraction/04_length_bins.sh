#!/usr/bin/env bash
# Step 04 (after step 03): sum the per-fragment tables into 100-150, 151-180 and
# 181-220 bp motif counts for the primary medulloblastoma libraries.
#   bash 04_length_bins.sh
set -euo pipefail
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/config.sh"
activate_env "${FINALE_ENV}"

S="${PKG}/scripts/00_extraction/33_length_binned_motifs.py"
python3 "${S}" \
    --input_dir "${WORK}/motifs_4mer" \
    --sample_map "${PKG}/data/sample_map.txt" \
    --out_dir "${WORK}/length_binned_per_sample"
python3 "${S}" --aggregate \
    --out_dir "${WORK}/length_binned_per_sample" \
    --aggregate_out "${WORK}/length_binned_motif_counts.tsv.gz"
