#!/usr/bin/env python3
"""Paired size-deconvolution changes in the framework of Zhou et al. (Nat Commun 2026).

Zhou et al. report that non-tumour cfDNA shortening (e.g. after radiotherapy) raises the
intra-/inter-nucleosomal amplitude ratio without raising the entropy ratio, whereas
tumour-derived shortening raises both. This script tabulates the within-patient change in
each ratio from the patient's own baseline, for all pairs and for pairs in which both samples
have tumour fraction below 5%, and compares the two on-treatment windows directly.
Exploratory: the entropy ratio was prespecified as a sensitivity metric only.

Run from the repository root.
Inputs:  data/size_decov_locked_ratios.tsv (QC-passed rows), data/crossfit_global_motif_scores.tsv
Output:  data/size_paired_pattern.tsv
"""
import numpy as np, pandas as pd
from scipy import stats
from pathlib import Path

R = Path("data"); TF_CUT = 0.05
Z = pd.read_csv(R / "size_decov_locked_ratios.tsv", sep="\t")
Z = Z[Z.qc_pass.astype(str).str.upper().isin(["TRUE", "1"])][["sample", "amp_ratio", "entropy_ratio"]]
S = pd.read_csv(R / "crossfit_global_motif_scores.tsv", sep="\t")[["sample", "patient", "timepoint", "FRAC"]]
d = S.merge(Z, on="sample")
base = d[d.timepoint == "baseline"].set_index("patient")


def summarise(delta):
    delta = delta.dropna()
    return dict(n=len(delta), n_up=int((delta > 0).sum()), median_change=delta.median(),
                wilcoxon_p=stats.wilcoxon(delta).pvalue if len(delta) else np.nan)


rows = []
for tp in ["post-rt", "mid-chemo"]:
    t = d[d.timepoint == tp].set_index("patient").join(base, rsuffix="_b", how="inner")
    for subset, sub in [("all pairs", t),
                        ("both samples tumour fraction < 5%", t[(t.FRAC < TF_CUT) & (t.FRAC_b < TF_CUT)])]:
        for metric in ["amp_ratio", "entropy_ratio"]:
            rows.append(dict(comparison=f"{tp} vs baseline", subset=subset, metric=metric,
                             **summarise(sub[metric] - sub[metric + "_b"])))
m = d[d.timepoint == "mid-chemo"].set_index("patient")
p = d[d.timepoint == "post-rt"].set_index("patient")
w = m.join(p, rsuffix="_p", how="inner")
for metric in ["amp_ratio", "entropy_ratio"]:
    rows.append(dict(comparison="mid-chemo vs post-rt", subset="patients with both", metric=metric,
                     **summarise(w[metric] - w[metric + "_p"])))
out = pd.DataFrame(rows)
out.to_csv(R / "size_paired_pattern.tsv", sep="\t", index=False)
pd.set_option("display.width", 200)
print(out.round(4).to_string(index=False))
