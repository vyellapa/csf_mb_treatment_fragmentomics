#!/usr/bin/env bash
# Step 00a: realignment to GRCh38 and ichorCNA, per archived EGA BAM.
# Runs cfdna_500k_nortcott_slurm.sh, the script used for the manuscript: Picard SamToFastq,
# fastp (default settings), bwa mem to hg38, samtools sort and index (no duplicate marking),
# Picard CollectRawWgsMetrics, readCounter (500 kb, MAPQ >= 20) and ichorCNA (no panel of
# normals). The script submits its own jobs with `sbatch --wait`, so run this launcher from a
# login node (e.g. inside tmux); it keeps ALIGN_JOBS libraries in flight, as the original
# `run_all` did. The script hard-codes cluster paths, so each library runs a copy in which
# only those paths are replaced by the values in config.sh.
#   bash 00a_align_ichorcna.sh
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${HERE}/config.sh"

SRC="${PKG}/scripts/00_extraction/cfdna_500k_nortcott_slurm.sh"
RUN="${WORK}/.cfdna_500k_nortcott_slurm.local.sh"
mkdir -p "${BAM_DIR}"

sed -e "s|^RES=.*|RES=\"${ICHOR_EXTDATA}\"|" \
    -e "s|^REF=.*|REF=\"${REF}\"|" \
    -e "s|^BIN=.*|BIN=\"${ICHOR_R_BIN}\"|" \
    -e "s|^ICHOR_DIR=.*|ICHOR_DIR=\"${ICHOR_SCRIPTS}\"|" \
    -e "s|/path/to/home/local/downloads/ichorCNA/scripts|${ICHOR_SCRIPTS}|g" \
    -e "s|/path/to/home/local/downloads/picard.jar|${PICARD_JAR}|g" \
    -e "s|~/local/downloads/picard.jar|${PICARD_JAR}|g" \
    -e "s|~/local/resources/hg38.fa|${REF}|g" \
    -e "s|/path/to/home/local/bin/readCounter|${READCOUNTER}|g" \
    "${SRC}" > "${RUN}"
chmod +x "${RUN}"

# The script names its output directory from the BAM basename and works relative to the
# current directory, so every library runs from $BAM_DIR.
cd "${BAM_DIR}"
find "${EGA_BAM_DIR}" -type f -name '*.bam' | sort > "${WORK}/ega_bam_list.txt"
echo "Archived BAMs: $(wc -l < "${WORK}/ega_bam_list.txt") -> outputs under ${BAM_DIR}"
xargs -P "${ALIGN_JOBS}" -I {} bash "${RUN}" {} < "${WORK}/ega_bam_list.txt"
echo "Done. Realigned BAMs and ichorCNA outputs are in ${BAM_DIR}/<sample>_500k/"
