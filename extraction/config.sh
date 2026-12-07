# Paths for the extraction steps. Edit, then submit every step from this directory
# (the SLURM steps find this file through $SLURM_SUBMIT_DIR, or $EXTRACTION_DIR if set).
# Values used for the manuscript run are in the comments.

PKG=/path/to/csf_mb_treatment_fragmentomics    # this repository (holds scripts/ and data/)
WORK=/path/to/work               # every output of steps 00a-08 goes under here
REF=/path/to/hg38.fa             # GRCh38 FASTA with .fai and BWA index
                                 #   /path/to/home/local/resources/hg38.fa

# Step 00a input: the archived EGA BAMs (EGAS00001005592), decrypted, one per library.
EGA_BAM_DIR=/path/to/ega_bams
# Step 00a output and the input to every later step: <sample>_500k/<sample>.bam
BAM_DIR="${WORK}/aligned"
                                 #   /path/to/home/projects/northcott/downloads/take2/bams
BAM_LIST="${WORK}/bam_list.txt"  # written by 00_prepare.sh, one BAM path per line

# Tools used by step 00a (cfdna_500k_nortcott_slurm.sh); bwa, fastp and samtools come from PATH.
PICARD_JAR=/path/to/picard.jar   #   /path/to/home/local/downloads/picard.jar
READCOUNTER=/path/to/readCounter #   /path/to/home/local/bin/readCounter (HMMcopy utils)
ICHOR_R_BIN=/path/to/r/env/bin   # directory holding the Rscript with ichorCNA installed
                                 #   /path/to/home/.conda/envs/r4/bin
ICHOR_EXTDATA=/path/to/ichorCNA/extdata   # gc/map 500-kb wigs and centromere file
ICHOR_SCRIPTS=/path/to/ichorCNA/scripts   # holds runIchorCNA.R
ALIGN_JOBS=7                     # libraries processed at once (as launched for the manuscript)

# Environments, set up as on the cluster. A value that is a directory is put first on PATH
# (as the original cluster runs used the finale env); any other value
# is a conda env name activated through CONDA_SH. Leave empty to use the current PATH.
CONDA_SH=~/miniforge3/etc/profile.d/conda.sh
FINALE_ENV=/path/to/envs/finale/bin   # finaletoolkit, pysam, pandas (steps 01, 04, 05, 07)
                                      #   /path/to/home/miniconda3/envs/finale/bin
FRAGLE_ENV=Fragle                     # pysam, pandas (step 06, as run; ~/miniforge3)

# Cores for the single-node break-site step (02); the manuscript run used 56 of 64.
BREAK_JOBS=56

activate_env() {
    [[ -n "${1:-}" ]] || return 0
    if [[ -d "$1" ]]; then
        export PATH="$1:${PATH}"
    elif [[ -f "${CONDA_SH}" ]]; then
        # shellcheck disable=SC1090
        source "${CONDA_SH}"
        conda activate "$1"
    else
        echo "ERROR: environment '$1' is neither a directory nor usable via ${CONDA_SH}" >&2
        return 1
    fi
}
