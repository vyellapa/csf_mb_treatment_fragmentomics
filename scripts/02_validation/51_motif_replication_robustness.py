#!/usr/bin/env python3
"""Robustness of the 148/256 replicated-motif count.

Asks whether the breadth of the motif shift is a multiple-testing artefact.
Four checks, all on the medulloblastoma analysis set (the join against
crossfit_global_motif_scores.tsv enforces that):

  1. Permutation null. Each patient's whole 256-motif paired difference vector is
     sign-flipped, which is the exact permutation for a paired design and preserves
     the inter-motif correlation induced by the compositional closure. The full
     replication rule is re-applied to each permuted data set.
  2. Positive control. The same null under the weaker single-timepoint criterion,
     to confirm the machinery can produce non-zero counts at all.
  3. Compositional check. The strongest k drivers are removed and the remaining
     sub-composition re-closed, to test whether the breadth is passive compensation.
  4. Split-half stability. Jaccard agreement of the called set between random
     halves of the patients.

Run from the repository root.  Writes data/motif_replication_robustness.tsv
"""
import numpy as np, pandas as pd
from scipy import stats
from pathlib import Path

R = Path("data"); SEED = 20260919; Q_CUT = 0.01; N_PERM = 2000; N_SPLIT = 200
rng = np.random.default_rng(SEED)

clr = pd.read_csv(R / "motif5_clr.tsv", sep="\t").set_index("sample")
S   = pd.read_csv(R / "crossfit_global_motif_scores.tsv", sep="\t").set_index("sample")
motifs = sorted(clr.columns)
meta = S[["patient", "timepoint"]].join(clr[motifs], how="inner")
M = pd.read_csv(R / "per_motif_treatment_effects.tsv", sep="\t").set_index("motif").loc[motifs]
tpv = np.asarray(meta.timepoint, dtype=object)
patv = np.asarray(meta.patient, dtype=object)
Y = meta[motifs].values


def diffs(mat, cols, tp, tpm, pm):
    b = pd.DataFrame(mat[tpm == "baseline"], index=pd.Index(pm[tpm == "baseline"]), columns=cols)
    f = pd.DataFrame(mat[tpm == tp], index=pd.Index(pm[tpm == tp]), columns=cols)
    c = b.index.intersection(f.index)
    return f.loc[c].values - b.loc[c].values


def bh(p):
    p = np.asarray(p); n = p.size; o = np.argsort(p); q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.clip(q, 0, 1)


def signed_rank_z(d):
    """Wilcoxon signed-rank z, normal approximation with tie correction, columnwise.
    |d| ranks are invariant under sign flips, which is what makes the permutation cheap."""
    a = np.abs(d); n = d.shape[0]
    r = np.apply_along_axis(stats.rankdata, 0, a)
    Wp = np.where(d > 0, r, 0).sum(axis=0)
    var = np.empty(d.shape[1])
    for j in range(d.shape[1]):
        _, c = np.unique(a[:, j], return_counts=True)
        var[j] = n * (n + 1) * (2 * n + 1) / 24.0 - ((c ** 3 - c).sum()) / 48.0
    return (Wp - n * (n + 1) / 4.0) / np.sqrt(var)


def passes(d):
    return bh(2 * stats.norm.sf(np.abs(signed_rank_z(d)))) < Q_CUT, np.sign(np.median(d, axis=0))


def replicated(dm, dp):
    (qm, sm), (qp, sp) = passes(dm), passes(dp)
    return qm & qp & (sm == sp) & (sm != 0)


Dm = diffs(Y, motifs, "mid-chemo", tpv, patv)
Dp = diffs(Y, motifs, "post-rt", tpv, patv)
obs = int(replicated(Dm, Dp).sum())
pub = int((M.replicated != "no").sum())
rows = []

# 1. permutation null
null = np.empty(N_PERM, int)
for k in range(N_PERM):
    null[k] = replicated(Dm * rng.choice([-1.0, 1.0], size=(Dm.shape[0], 1)),
                         Dp * rng.choice([-1.0, 1.0], size=(Dp.shape[0], 1))).sum()
p_perm = (null >= obs).mean()
rows.append(dict(check="permutation_null", statistic=obs, null_mean=null.mean(),
                 null_max=int(null.max()), p_value=p_perm if p_perm > 0 else f"<{1/N_PERM}",
                 note=f"{N_PERM} patient-level sign flips; full replication rule"))

# 2. positive control
sing = np.array([int(passes(Dm * rng.choice([-1.0, 1.0], size=(Dm.shape[0], 1)))[0].sum())
                 for _ in range(500)])
rows.append(dict(check="positive_control_single_timepoint",
                 statistic=int(passes(Dm)[0].sum()), null_mean=sing.mean(),
                 null_max=int(sing.max()), p_value=(sing >= passes(Dm)[0].sum()).mean(),
                 note="weaker one-timepoint criterion; confirms the null can be non-zero"))

# 3. compositional check
P = np.exp(Y); P = P / P.sum(axis=1, keepdims=True)
order = list(M.mid_lmm_clr.abs().sort_values(ascending=False).index)
mi = {m: i for i, m in enumerate(motifs)}
for k in [0, 10, 20, 40, 64]:
    keep = [m for m in motifs if m not in set(order[:k])]
    sub = P[:, [mi[m] for m in keep]]; sub = sub / sub.sum(axis=1, keepdims=True)
    l = np.log(sub); c = l - l.mean(axis=1, keepdims=True)
    n = int(replicated(diffs(c, keep, "mid-chemo", tpv, patv),
                       diffs(c, keep, "post-rt", tpv, patv)).sum())
    rows.append(dict(check=f"subcomposition_drop_top{k}", statistic=n, null_mean=np.nan,
                     null_max=np.nan, p_value=np.nan,
                     note=f"{n}/{len(keep)} = {n/len(keep):.0%} of the remaining motifs"))

# 4. split-half stability
pats = np.array(sorted(set(patv)), dtype=object); J = []
for _ in range(N_SPLIT):
    pp = rng.permutation(pats); sets = []
    for h in (set(pp[:len(pp) // 2]), set(pp[len(pp) // 2:])):
        mk = np.array([p in h for p in patv])
        sets.append(set(np.array(motifs)[replicated(
            diffs(Y[mk], motifs, "mid-chemo", tpv[mk], patv[mk]),
            diffs(Y[mk], motifs, "post-rt", tpv[mk], patv[mk]))]))
    u = len(sets[0] | sets[1]); J.append(len(sets[0] & sets[1]) / u if u else np.nan)
J = np.array(J, float)
rows.append(dict(check="split_half_jaccard", statistic=np.nanmedian(J), null_mean=np.nan,
                 null_max=np.nan, p_value=np.nan,
                 note=f"IQR {np.nanpercentile(J,25):.2f}-{np.nanpercentile(J,75):.2f} "
                      f"over {N_SPLIT} random splits of {len(pats)} patients"))

# effect sizes
pct = M.loc[M.replicated != "no", "mid_paired_median_pct"].abs()
rows.append(dict(check="effect_size_median_pct", statistic=pct.median(), null_mean=np.nan,
                 null_max=np.nan, p_value=np.nan,
                 note=f"IQR {pct.quantile(.25):.1f}-{pct.quantile(.75):.1f}%; "
                      f"{(pct>5).sum()}/{len(pct)} exceed 5%"))

out = pd.DataFrame(rows)
out.to_csv(R / "motif_replication_robustness.tsv", sep="\t", index=False)
print(f"published replicated count: {pub}/256 (full rule incl. mixed model)")
print(f"paired-test-only count:     {obs}/256\n")
print(out.to_string(index=False))
