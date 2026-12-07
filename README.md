# CSF cell-free DNA end motifs during medulloblastoma treatment

Code for:

> A treatment-associated cell-free DNA end-motif signature in cerebrospinal fluid from children
> with medulloblastoma. (Manuscript submitted.)

The scripts reproduce every number and figure in the paper from the assembled fragment-end
tables. `extraction/` documents and reruns the upstream steps from aligned BAMs.

## Overview

![Study workflow (Figure 6 of the manuscript)](docs/workflow.png)

## Contents

    run_all.sh     reruns every analysis, then the figures
    scripts/       the analysis (see below); make_figures.py draws every figure into figures/
    extraction/    cluster steps from aligned BAMs to the fragment-level tables in data/
    docs/          workflow figure shown above

## Data

The sequencing data are at the European Genome-phenome Archive under controlled access
(EGAS00001005592). The data access agreement limits any material derived from them to
authorized users, so this repository holds code only: no per-sample, clinical or summary tables.
Researchers granted access can rebuild `data/` from the archived BAMs with `extraction/` and
then run `run_all.sh`.

## Requirements

Tested with R 4.4.3 (data.table 1.17.0, lme4 1.1.36, lmerTest 3.2.1, pROC 1.18.5, NMF 0.28,
quadprog 1.5.8, clue 0.3.66) and Python 3.14 (numpy 2.4.6, pandas 3.0.3, matplotlib 3.10.9,
scipy 1.17.1).

## Running

From the repository root:

    ./run_all.sh                 # everything; set PYTHON=/path/to/python if needed
    SKIP_NMF=1 ./run_all.sh      # keep the NMF fits in data/ (the slowest step)
    python3 scripts/make_figures.py   # figures only, from the tables in data/

Every script reads and writes `data/`, so a rerun overwrites the tables in place. The
patient-held-out cross-fit (script 21) reuses the fold assignment in
`data/crossfit_patient_folds.tsv` if that file exists and otherwise draws new folds; set
`REDRAW_FOLDS=1` to force a new draw. Fold assignment and patient-bootstrap intervals depend on
the order of patient IDs, so a rebuild can differ from the published values in the last digit.

`01_core/01_assemble.R` reads the per-library FinaleToolkit outputs (3.3 GB) and
`04_regional/47_cn_dosage_treatment_slope.py` reads the 500-kb per-bin motif tables (1.3 GB);
`extraction/` regenerates both.

## Scripts

    00_extraction/  per-BAM extractors run on the cluster (alignment and ichorCNA, FinaleToolkit
                    end motifs, coordinate-level break sites and duplicate fraction,
                    length-stratified motifs, fragment lengths, brain-marker fragment ends)
    01_core/        01 assembly, 01b centred log-ratio motif table, 20 clinical map,
                    03 NMF end-motif profiles (rank survey, rank-5 fit; NMF_K=3 and NMF_K=7
                    for the sensitivity fits), 23 NMF treatment effects,
                    13 brain-marker fragment ends, 14 fragment lengths
    02_validation/  21 patient-held-out cross-fit (primary score), 52 locked-score metrics,
                    49 tumour fraction, low-tumour strata, trajectory and eventual outcome,
                    55 other embryonal tumours, 59 score weights against NMF profiles,
                    53 time from diagnosis at baseline, 61 duplicate-fraction models,
                    56 duplicate-adjusted per-motif models, 34 length strata,
                    42 deduplicated reproduction, 54 duplicate fraction in the cross-fit,
                    36 outcome-group transfer, 50 per-motif effects, 60 CpG effect at fixed GC,
                    58 nuclease signatures and motif diversity, 51 replication-rule robustness,
                    62 comparison of the two treatment windows
    03_size/        28–30 nucleosomal size decomposition, 31 paired size changes (Table 1)
    04_regional/    47 regional copy-number dosage and the treatment change

## Figures

`scripts/make_figures.py` writes each figure as PNG (600 dpi) and vector PDF.

| file | figure |
| --- | --- |
| `fig_cohort` | Figure 1 |
| `fig_motif` | Figure 2 |
| `fig_score` | Figure 3 |
| `fig_modality` | Figure 4 |
| `fig_longitudinal` | Figure 5 |
| `fig_workflow` | Figure 6 |
| `fig_origin` | Supplementary Figure S1 |
| `fig_s5_nmf_rank` | Supplementary Figure S2 |
| `fig_s4_profiles` | Supplementary Figure S3 |
| `fig_s1_coverage` | Supplementary Figure S4 |
| `fig_s2_alternatives` | Supplementary Figure S5 |
| `fig_outcome` | Supplementary Figure S6 |

## Treatment phases

Patients were treated on SJMB03, which gives craniospinal irradiation before chemotherapy. The
phases are, in order:

1. baseline (post-operative)
2. post-rt (after radiotherapy, before chemotherapy)
3. mid-chemo (after two of four cycles)
4. end-tx
5. off-therapy (3, 9 and 15 months)
