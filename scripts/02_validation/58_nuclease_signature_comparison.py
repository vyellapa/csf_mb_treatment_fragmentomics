#!/usr/bin/env python3
"""Compositional comparison of the treatment-associated motif shift with published
nuclease end-motif signatures, and motif diversity before and after treatment.

Signatures follow Zhou et al. (PNAS 2023), derived from plasma and urine of nuclease-deficient
mice and human plasma: DNASE1L3, C-end with "CC"-initiated motifs; DNASE1, T-end with
"TG"-initiated motifs; DFFB, A-end motifs. Their nonspecific profile (F-profile VI), reported to
rise under chemoradiotherapy, corresponds to a more even motif distribution, i.e. higher motif
diversity. This is a comparison of described features, not a deconvolution against the
published profile matrices, and nuclease activity in CSF was not measured.

Run from the repository root.
Inputs:  data/per_motif_treatment_effects.tsv, data/motif5_clr.tsv,
         data/crossfit_global_motif_scores.tsv
Outputs: data/nuclease_signature_classes.tsv, data/motif_diversity_paired.tsv
"""
import numpy as np, pandas as pd
from scipy import stats
from pathlib import Path

R = Path("data")
M = pd.read_csv(R / "per_motif_treatment_effects.tsv", sep="\t")
m = M.motif
classes = [
    ("A-end", "DFFB", m.str[0] == "A"),
    ("C-end", "DNASE1L3", m.str[0] == "C"),
    ("CC-initiated", "DNASE1L3", m.str[:2] == "CC"),
    ("T-end", "DNASE1", m.str[0] == "T"),
    ("TG-initiated", "DNASE1", m.str[:2] == "TG"),
    ("G-end", "none assigned", m.str[0] == "G"),
    ("CG-initiated", "none assigned", m.str[:2] == "CG"),
]
rows = []
for name, nuclease, mask in classes:
    a, rest = M[mask], M[~mask]
    rows.append(dict(motif_class=name, published_association=nuclease, n_motifs=int(mask.sum()),
                     median_effect_postrt=a.postrt_lmm_clr.median(),
                     median_effect_midchemo=a.mid_lmm_clr.median(),
                     replicated_up=int((a.replicated == "up").sum()),
                     replicated_down=int((a.replicated == "down").sum()),
                     mannwhitney_p_midchemo_vs_other_motifs=stats.mannwhitneyu(a.mid_lmm_clr, rest.mid_lmm_clr).pvalue))
pd.DataFrame(rows).to_csv(R / "nuclease_signature_classes.tsv", sep="\t", index=False)

# motif diversity: normalised Shannon entropy of the 256 motif frequencies
C = pd.read_csv(R / "motif5_clr.tsv", sep="\t").set_index("sample")
P = np.exp(C); P = P.div(P.sum(axis=1), axis=0)
mds = (-(P * np.log(P)).sum(axis=1) / np.log(256)).rename("mds")
S = pd.read_csv(R / "crossfit_global_motif_scores.tsv", sep="\t")[["sample", "patient", "timepoint"]]
d = S.merge(mds, left_on="sample", right_index=True)
b = d[d.timepoint == "baseline"].set_index("patient")
out = []
for tp in ["post-rt", "mid-chemo"]:
    t = d[d.timepoint == tp].set_index("patient").join(b, rsuffix="_b", how="inner")
    dd = t.mds - t.mds_b
    out.append(dict(contrast=f"{tp} vs baseline", n_pairs=len(dd), n_up=int((dd > 0).sum()),
                    median_change=dd.median(), wilcoxon_p=stats.wilcoxon(dd).pvalue))
pd.DataFrame(out).to_csv(R / "motif_diversity_paired.tsv", sep="\t", index=False)

pd.set_option("display.width", 220)
print(pd.DataFrame(rows).round(4).to_string(index=False)); print(pd.DataFrame(out).to_string(index=False))
