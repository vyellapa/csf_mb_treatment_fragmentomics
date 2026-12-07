#!/usr/bin/env python3
"""Comparison of the two on-treatment windows (Results, "The signature is present before
chemotherapy..."; Fig. 4). Moved out of make_figures.py on 2026-10-02 so that every statistic
the text quotes is written to a table.

Per motif, the median within-patient CLR change from baseline at each window; the direct paired
difference between windows (mid-chemotherapy minus post-radiotherapy) with a Wilcoxon signed-rank
test and Benjamini-Hochberg control in the patients sampled at both; agreement of the two effect
vectors (Pearson r, cosine, least-squares slope); like-for-like counts in the patients with all
three samples; Fisher's exact test for CpG-containing motifs among the differing motifs; the
return-toward-baseline classification; and held-out AUCs when each window is scored with the
mid-chemotherapy and with the post-radiotherapy weight vector.

Run from the repository root.
Inputs:  data/motif5_clr.tsv, data/crossfit_global_motif_scores.tsv
Outputs: data/window_motif_effects.tsv      per motif: both effects, between-window difference, q, cpg
         data/window_comparison_stats.tsv   r, cosine, slope, n, Fisher odds ratio and p
         data/window_comparison_summary.tsv counts of differing motifs by comparison and patient set
         data/window_cpg_return.tsv         differing motifs moving toward or away from baseline
         data/window_cross_auc.tsv          held-out AUC of each window under each weight vector
"""
import numpy as np, pandas as pd
from scipy.stats import wilcoxon, fisher_exact
from pathlib import Path

R = Path("data")


def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p)
    qq = p[o] * n / np.arange(1, n + 1)
    qq = np.minimum.accumulate(qq[::-1])[::-1]
    out = np.empty(n); out[o] = np.minimum(qq, 1); return out


def auc(pos, neg):
    """P(score_treatment > score_baseline), Mann-Whitney form."""
    pos, neg = np.asarray(pos, float), np.asarray(neg, float)
    cmp = pos[:, None] - neg[None, :]
    return float((cmp > 0).mean() + 0.5 * (cmp == 0).mean())


S = pd.read_csv(R / "crossfit_global_motif_scores.tsv", sep="\t")
MM = pd.read_csv(R / "motif5_clr.tsv", sep="\t").set_index("sample")
mot = list(MM.columns)
Sx = S[S["sample"].isin(MM.index)]


def bytp(tp):
    s = Sx[Sx.timepoint == tp].drop_duplicates("patient")
    X = MM.loc[s["sample"].tolist()].copy(); X.index = pd.Index(s["patient"].tolist()); return X


Cb, Cm, Cp = bytp("baseline"), bytp("mid-chemo"), bytp("post-rt")
pm = sorted(set(Cm.index) & set(Cb.index)); pp = sorted(set(Cp.index) & set(Cb.index))
em = (Cm.loc[pm] - Cb.loc[pm]).median(); ep = (Cp.loc[pp] - Cb.loc[pp]).median()
both = sorted(set(Cm.index) & set(Cp.index)); D = Cm.loc[both] - Cp.loc[both]
pv = np.array([wilcoxon(D[k].values).pvalue for k in mot])
q = bh(pv); med = D.median().values
cg = np.array([("CG" in k) for k in mot])
sig = q < 0.05; nsig = int(sig.sum())
tab = [[int((sig & cg).sum()), int((sig & ~cg).sum())], [int((~sig & cg).sum()), int((~sig & ~cg).sum())]]
orat, fp = fisher_exact(tab)
r = float(np.corrcoef(em, ep)[0, 1]); slope = float(np.polyfit(ep, em, 1)[0])
cos = float(np.dot(em, ep) / np.linalg.norm(em) / np.linalg.norm(ep))

pd.DataFrame(dict(motif=mot, postrt_vs_base=ep.values, midchemo_vs_base=em.values,
                  midchemo_minus_postrt=med, wilcoxon_p=pv, q=q, cpg=cg)).to_csv(
    R / "window_motif_effects.tsv", sep="\t", index=False)

pd.DataFrame([
    dict(statistic="pearson_r", value=r, note="median per-motif change vectors, mid-chemo vs post-RT"),
    dict(statistic="cosine", value=cos, note=""),
    dict(statistic="slope", value=slope, note="least squares, mid-chemo on post-RT"),
    dict(statistic="n_patients_post_rt_pairs", value=len(pp), note=""),
    dict(statistic="n_patients_mid_chemo_pairs", value=len(pm), note=""),
    dict(statistic="n_patients_both_windows", value=len(both), note=""),
    dict(statistic="n_motifs_differ_q05", value=nsig, note="paired Wilcoxon, BH q < 0.05, patients with both windows"),
    dict(statistic="n_differ_cpg", value=tab[0][0], note="of 47 CpG-containing motifs"),
    dict(statistic="n_differ_noncpg", value=tab[0][1], note="of 209 motifs without CpG"),
    dict(statistic="fisher_odds_ratio", value=orat, note="CpG-containing among differing motifs"),
    dict(statistic="fisher_p", value=fp, note="two-sided"),
    dict(statistic="max_abs_change_postrt", value=float(np.abs(ep).max()), note="CLR"),
    dict(statistic="max_abs_change_midchemo", value=float(np.abs(em).max()), note="CLR"),
    dict(statistic="max_abs_between_window", value=float(np.abs(med).max()), note="CLR"),
]).to_csv(R / "window_comparison_stats.tsv", sep="\t", index=False)

tri = sorted(set(Cb.index) & set(Cm.index) & set(Cp.index))
def n_diff(A, B):
    dd = A.loc[tri] - B.loc[tri]
    return int((bh(np.array([wilcoxon(dd[k].values).pvalue for k in mot])) < 0.05).sum())
pd.DataFrame([
    dict(comparison="post-rt vs baseline", patients="all three samples", n_patients=len(tri), n_motifs_q05=n_diff(Cp, Cb)),
    dict(comparison="mid-chemo vs baseline", patients="all three samples", n_patients=len(tri), n_motifs_q05=n_diff(Cm, Cb)),
    dict(comparison="mid-chemo vs post-rt", patients="all three samples", n_patients=len(tri), n_motifs_q05=n_diff(Cm, Cp)),
    dict(comparison="mid-chemo vs post-rt", patients="both on-treatment samples", n_patients=len(both), n_motifs_q05=nsig),
]).to_csv(R / "window_comparison_summary.tsv", sep="\t", index=False)

back = np.sign(med) == -np.sign(ep.values)
pd.DataFrame([dict(motifs=lab, n_differ=int((sig & m).sum()), n_higher_mid=int((sig & m & (med > 0)).sum()),
                   n_toward_baseline=int((sig & m & back).sum()), n_away_from_baseline=int((sig & m & ~back).sum()))
              for lab, m in [("contains CG", cg), ("no CpG", ~cg)]]).to_csv(R / "window_cpg_return.tsv", sep="\t", index=False)

rows = []
for tp in ["post-rt", "mid-chemo"]:
    for wv, col in [("mid-chemo", "chemo_score"), ("post-rt", "postrt_score")]:
        rows.append(dict(window=tp, weights=wv, auc=auc(S[S.timepoint == tp][col], S[S.timepoint == "baseline"][col]),
                         n_treat=int((S.timepoint == tp).sum()), n_base=int((S.timepoint == "baseline").sum())))
pd.DataFrame(rows).to_csv(R / "window_cross_auc.tsv", sep="\t", index=False)

print(f"{nsig}/256 motifs differ between windows (n = {len(both)}); CpG {tab[0][0]} of 47 vs {tab[0][1]} of 209, "
      f"OR {orat:.2f}, p {fp:.3f}; r {r:.3f}, cosine {cos:.3f}, slope {slope:.2f}; "
      f"all-three-sample counts {n_diff(Cp, Cb)}, {n_diff(Cm, Cb)}, {n_diff(Cm, Cp)}")
