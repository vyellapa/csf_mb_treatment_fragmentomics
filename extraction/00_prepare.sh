#!/usr/bin/env bash
# Step 00: BAM list, 500-kb autosomal bins and a record of tool versions.
# Run once, on a login node, after step 00a and before submitting anything else:
#   bash 00_prepare.sh
set -euo pipefail
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/config.sh"

[[ -f "${REF}" && -f "${REF}.fai" ]] || { echo "ERROR: ${REF} or its .fai is missing" >&2; exit 1; }
mkdir -p "${WORK}"

find "${BAM_DIR}" -type f -name '*.bam' | sort > "${BAM_LIST}"
N=$(wc -l < "${BAM_LIST}")
echo "BAMs: ${N} (the manuscript run had 534) -> ${BAM_LIST}"

# Pre-built so the array tasks of step 01 do not race to create it.
bash "${PKG}/scripts/00_extraction/make_bins_bed.sh" "${REF}.fai" 500000 "${WORK}/bins_500kb_autosomes.bed"

activate_env "${FINALE_ENV}"
{
    echo "date	$(date -Iseconds)"
    echo "samtools	$(samtools --version | head -1)"
    echo "bedtools	$(bedtools --version)"
    echo "bwa	$(bwa 2>&1 | awk '/^Version/{print $2}')"
    echo "fastp	$(fastp --version 2>&1 | head -1)"
    echo "picard	$(java -jar "${PICARD_JAR}" SamToFastq --version 2>&1 | tail -1)"
    echo "finaletoolkit	$(python -c 'import importlib.metadata as m; print(m.version("finaletoolkit"))' 2>/dev/null || echo unknown)"
    echo "pysam	$(python -c 'import pysam; print(pysam.__version__)' 2>/dev/null || echo unknown)"
    echo "python	$(python --version 2>&1)"
    echo "R	$(R --version 2>/dev/null | head -1)"
} > "${WORK}/tool_versions.txt"
cat "${WORK}/tool_versions.txt"

echo
echo "Next, from this directory:"
echo "  sbatch --array=1-${N} 01_finaletoolkit.sbatch"
echo "  sbatch 02_break_sites.sbatch"
echo "  sbatch --array=1-${N} 03_4mer_extended.sbatch"
echo "  sbatch --array=0-9 05_fraglen.sbatch"
echo "  sbatch 06_brain_origin.sbatch"
