#!/usr/bin/env bash
# Step 07 (after steps 01-06): rebuild the extraction-derived files of data/ under
# $WORK/rebuild/data, leaving the package's own data/ untouched.
#   bash 07_assemble.sh
set -euo pipefail
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/config.sh"
activate_env "${FINALE_ENV}"

R="${WORK}/rebuild"
mkdir -p "${R}/data"
cp "${PKG}/data/sample_map.txt" "${R}/data/"
ln -sfn "${WORK}/rmds_out" "${R}/rmds_out"

# meta.rds, motif5_mat.rds, motif3_mat.rds, sample_qc.rds, bins.rds, then motif5_clr.tsv
( cd "${R}" && Rscript "${PKG}/scripts/01_core/01_assemble.R" \
            && Rscript "${PKG}/scripts/01_core/01b_motif5_clr.R" )

python3 "${PKG}/scripts/00_extraction/14_fraglen.py" --bam_dir /tmp --out_dir "${WORK}/fraglen" --aggregate
cp "${WORK}/fraglen/fraglen_histogram.tsv" "${WORK}/fraglen/fraglen_summary.tsv" "${R}/data/"
cp "${WORK}/cfdna_breaks_compact/compact_break_motifs.tsv.gz" "${R}/data/"
cp "${WORK}/length_binned_motif_counts.tsv.gz" "${R}/data/"
cp "${WORK}/brain_origin/brain_origin_per_marker.tsv" \
   "${WORK}/brain_origin/brain_origin_celltype.tsv" \
   "${WORK}/brain_origin/brain_origin_wide.tsv" "${R}/data/"

# ichorCNA (step 00a): segment files, and tumour fraction, ploidy and sex per library
mkdir -p "${R}/data/segs"
cp "${BAM_DIR}"/*_500k/*_Y.seg.txt "${R}/data/segs/"
Rscript "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/ichorcna_params.R" \
    "${BAM_DIR}" "${R}/data/ichorcna_params.tsv"

echo "Rebuilt files in ${R}/data."
