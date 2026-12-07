# Extraction: archived BAMs to the fragment-level tables in `data/`

These steps regenerate every fragment-level input the analysis reads, with the settings
used for the manuscript. They call the extractors in `../scripts/00_extraction/`; nothing here
re-implements them.

Set the paths in `config.sh`, then run the steps from this directory (the SLURM steps
read `config.sh` through `$SLURM_SUBMIT_DIR`). Step 00a comes first and step 00 after it.
Steps 01, 02, 03, 05 and 06 are then independent and can run at the same time; 04 needs 03,
and 07 needs all of them.

| step | command | extractor | settings | output under `$WORK` | file in `data/` |
| --- | --- | --- | --- | --- | --- |
| 00a | `bash 00a_align_ichorcna.sh` (login node) | `cfdna_500k_nortcott_slurm.sh` | Picard SamToFastq; fastp (defaults); bwa mem to hg38; sort, index, no duplicate marking; Picard CollectRawWgsMetrics; readCounter 500 kb, MAPQ ≥ 20; ichorCNA without a panel of normals, normal 0.5–0.95, ploidy 2–3, max CN 5, subclonal states 1 and 3, trained on chr1–22 | `aligned/<sample>_500k/` | `segs/*_Y.seg.txt`; `FRAC`, `PL`, `GEN` in `sample_map.txt` (via step 07) |
| 00 | `bash 00_prepare.sh` | `make_bins_bed.sh` | 500-kb autosomal bins | `bam_list.txt`, `bins_500kb_autosomes.bed`, `tool_versions.txt` | |
| 01 | `sbatch --array=1-N 01_finaletoolkit.sbatch` | `cfdna_rmds_slurm.sh` (FinaleToolkit) | k = 4, MAPQ ≥ 20, single-strand mode (forward read-1 fragments, reference 4-mer), no length filter acts in v0.12.0, no deduplication; output is frequencies | `rmds_out/` | `motif5_mat.rds`, `motif3_mat.rds`, `bins.rds`, `meta.rds`, `sample_qc.rds`, `motif5_clr.tsv` (via step 07) |
| 02 | `sbatch 02_break_sites.sbatch` | `extract_cfdna_breaks_locked.sh` via `run_extract_64core.sh`, then `compact_break_sites.py` | properly paired read 1, MAPQ ≥ 60, no soft/hard clipping, no secondary/supplementary/QC-fail, 80–500 bp; exact-coordinate deduplication | `cfdna_breaks_locked/`, `cfdna_breaks_compact/` | `compact_break_motifs.tsv.gz` |
| 03 | `sbatch --array=1-N 03_4mer_extended.sbatch` | `run_4mer_extended_2026-03-31.sh` | properly paired read 1, MAPQ ≥ 60, no soft clipping, no supplementary; no length filter, no deduplication | `motifs_4mer/` | |
| 04 | `bash 04_length_bins.sh` | `33_length_binned_motifs.py` | 100–150, 151–180, 181–220 bp; primary medulloblastoma libraries | `length_binned_motif_counts.tsv.gz` | `length_binned_motif_counts.tsv.gz` |
| 05 | `sbatch --array=0-9 05_fraglen.sbatch` | `14_fraglen.py` | properly paired read 1, not duplicate-flagged, MAPQ ≥ 30, 50–500 bp | `fraglen/` | `fraglen_histogram.tsv`, `fraglen_summary.tsv` (via step 07) |
| 06 | `sbatch 06_brain_origin.sbatch` | `13_brain_origin.py` | CpG 5′-end fraction within ±2 kb of 10 brain methylation markers | `brain_origin/` | `brain_origin_per_marker.tsv`, `brain_origin_celltype.tsv`, `brain_origin_wide.tsv` |
| 07 | `bash 07_assemble.sh` | `01_assemble.R`, `01b_motif5_clr.R`, `14_fraglen.py --aggregate`, `ichorcna_params.R` | | `rebuild/data/` | |

`N` is the number of lines in `$WORK/bam_list.txt` (534 for the manuscript run).
`04_regional/47_cn_dosage_treatment_slope.py` reads the 500-kb per-bin tables directly:
run it with `--motif-dir $WORK/rmds_out`.

## Notes

- FinaleToolkit v0.12.0 receives the 50–500 bp bounds in step 01 but does not apply them, so the
  primary motif frequencies include all proper-pair fragment lengths.
- Steps 04 and 07 also read `data/sample_map.txt` (library, timepoint, patient, subgroup and
  coverage), which comes from the EGA and trial metadata and is not produced here.
- Download and decryption from EGA (EGAS00001005592) are not included; step 00a starts from the
  decrypted BAMs.
- Tool versions: bwa 0.7.17-r1188, Picard 2.27.5, samtools 1.14 (htslib 1.17), fastp 0.23.2,
  FinaleToolkit 0.12.0, ichorCNA 0.3.2. `00_prepare.sh` records the versions used for a rerun in
  `tool_versions.txt`.
