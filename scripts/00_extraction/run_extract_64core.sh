#!/usr/bin/env bash
# High-throughput launcher for a 64-core / 512-GB node.
# Usage: bash run_extract_64core.sh BAM_DIR_OR_PATH_LIST REF_FASTA OUTPUT_DIR [JOBS]

set -euo pipefail

if [[ $# -lt 3 || $# -gt 4 ]]; then
    echo "Usage: $0 BAM_DIR_OR_PATH_LIST REF_FASTA OUTPUT_DIR [JOBS]" >&2
    exit 1
fi

BAM_INPUT=$1
REF=$2
OUT_DIR=$3
JOBS=${4:-56}
SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
EXTRACTOR="${SCRIPT_DIR}/extract_cfdna_breaks_locked.sh"
LOCAL_SCRATCH=${LOCAL_SCRATCH:-/path/to/home/projects/northcott/cfdna_tmp}

for tool in samtools bedtools awk sort gzip xargs; do
    if ! command -v "${tool}" >/dev/null 2>&1; then
        echo "ERROR: required program not found: ${tool}" >&2
        exit 1
    fi
done
if [[ ! -d "${BAM_INPUT}" && ! -f "${BAM_INPUT}" ]]; then
    echo "ERROR: BAM directory or path list not found: ${BAM_INPUT}" >&2
    exit 1
fi
if [[ ! -f "${REF}" || ! -f "${REF}.fai" ]]; then
    echo "ERROR: reference or FASTA index missing: ${REF}" >&2
    exit 1
fi
if ! [[ "${JOBS}" =~ ^[0-9]+$ ]] || (( JOBS < 1 || JOBS > 64 )); then
    echo "ERROR: JOBS must be an integer from 1 through 64" >&2
    exit 1
fi

mkdir -p "${OUT_DIR}" "${OUT_DIR}/logs"

# Put temporary BED/sequence files on node-local scratch when available.
# Set LOCAL_SCRATCH explicitly on clusters whose local disk uses another path.
if [[ -n "${LOCAL_SCRATCH:-}" ]]; then
    mkdir -p "${LOCAL_SCRATCH}"
    export TMPDIR="${LOCAL_SCRATCH}"
fi

export MIN_MAPQ=${MIN_MAPQ:-60}
export MIN_FRAG_LEN=${MIN_FRAG_LEN:-80}
export MAX_FRAG_LEN=${MAX_FRAG_LEN:-500}
export SAMTOOLS_THREADS=1

echo "Launching up to ${JOBS} concurrent BAMs" >&2
echo "BAM input:     ${BAM_INPUT}" >&2
echo "Reference:     ${REF}" >&2
echo "Output:        ${OUT_DIR}" >&2
echo "TMPDIR:        ${TMPDIR:-/tmp}" >&2

if command -v parallel >/dev/null 2>&1; then
    PARALLEL_ARGS=(
        --jobs "${JOBS}"
        --load 95%
        --memfree 8G
        --halt soon,fail=1
        --joblog "${OUT_DIR}/logs/parallel_joblog.tsv"
        --results "${OUT_DIR}/logs"
    )
    if [[ -d "${BAM_INPUT}" ]]; then
        find "${BAM_INPUT}" -type f -name '*.bam' -print0 |
        parallel -0 "${PARALLEL_ARGS[@]}" \
            bash "${EXTRACTOR}" {} "${REF}" "${OUT_DIR}"
    else
        awk 'NF && $1 !~ /^#/' "${BAM_INPUT}" |
        parallel "${PARALLEL_ARGS[@]}" \
            bash "${EXTRACTOR}" {} "${REF}" "${OUT_DIR}"
    fi
else
    echo "GNU Parallel not found; using xargs -P ${JOBS}." >&2
    if [[ -d "${BAM_INPUT}" ]]; then
        find "${BAM_INPUT}" -type f -name '*.bam' -print0
    else
        # Convert the newline-delimited path file to a NUL-delimited stream so
        # paths containing spaces remain safe.
        while IFS= read -r bam || [[ -n "${bam}" ]]; do
            [[ -z "${bam}" || "${bam}" == \#* ]] && continue
            printf '%s\0' "${bam}"
        done < "${BAM_INPUT}"
    fi |
    xargs -0 -P "${JOBS}" -I {} bash -c '
        bam=$1
        extractor=$2
        ref=$3
        out_dir=$4
        name=$(basename "${bam}" .bam)
        bash "${extractor}" "${bam}" "${ref}" "${out_dir}" \
            > "${out_dir}/logs/${name}.log" 2>&1
    ' _ {} "${EXTRACTOR}" "${REF}" "${OUT_DIR}"
fi

echo "All BAMs completed successfully." >&2
