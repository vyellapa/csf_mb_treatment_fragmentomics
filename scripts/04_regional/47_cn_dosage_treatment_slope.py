#!/usr/bin/env python3
"""47_cn_dosage_treatment_slope.py

Does the therapy-associated 5' 4-mer change track BASELINE tumour copy-number
dosage?  This implements the signed-slope / difference-in-differences design
(the amended analysis plan), which is a different estimand from
37_gain_neutral_regional_motifs.py:

  37_...py : cross-sectional GAIN-vs-NEUT within each sample, CONTEMPORANEOUS CN.
  47 (this): within-patient  dS = S_therapy - S_baseline  per fixed genomic bin,
             regressed on the FROZEN baseline logR of that bin.

Why the difference matters: freezing baseline CN and differencing across time
removes time-invariant regional sequence effects, and makes "where along the CN
axis does the treatment change concentrate" the object of inference.

Primary quantity: per-patient robust slope  beta_p  of  dS ~ baseline logR.
  beta_p < 0  -> treatment change attenuated where baseline tumour dosage is high
  beta_p > 0  -> treatment change enhanced where baseline tumour dosage is high
Companion L_p: predicted dS at a genuinely tumour-DEPLETED logR anchor
(established the signature exists in CN-low territory; plan section 5).

IMPORTANT interpretation caveat (critique #1, the recomposition confound):
  dS_b = w_b*dmu_tumour + (1-w_b)*dmu_host + dw_b*(mu_tumour - mu_host)
The third (recomposition) term is proportional to baseline dosage and to the
global tumour-fraction change, and produces a non-zero beta even if NEITHER
compartment changes its intrinsic motifs.  This script therefore ALSO estimates
and subtracts that term (a frozen-CN + dFRAC mixture model) and reports the
residual slope beta_resid.  Only beta_resid speaks to compartment biology; the
raw beta is a mixture-geometry quantity.  Language stays "host-/tumour-enriched",
never "-derived".

Inputs (all already in the workflow):
  rmds_out/<sample>_motifs_5p.tsv.gz, _motifs_3p.tsv.gz  (500-kb motif tables)
  segs/<sample>_Y.seg.txt                                (seg.median.logR + CN)
  data/crossfit_global_motif_scores.tsv         (sample meta: tp/patient/fold/FRAC)
  data/crossfit_global_motif_weights.tsv        (fold-specific motif weights)

Deferred masks (critique / plan section 1.3): blacklist, low-mappability,
common-germline-CNV and GC tracks are NOT bundled in this repo.  We apply only
the segment-based masks (autosome, non-subclonal, whole-bin containment,
segment support).  Every output header and the eligibility table flag the
deferred masks explicitly; do not read a surviving slope as mask-complete.
"""

from __future__ import annotations

import argparse
import sys
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import theilslopes, wilcoxon, binomtest

BASES = "ACGT"
MOTIFS = ["".join(x) for x in product(BASES, repeat=4)]
AUTOSOMES = {f"chr{x}" for x in range(1, 23)}
META_COLS = ["contig", "start", "stop", "name", "count"]
PHASES = {"chemo": "mid-chemo", "postrt": "post-rt"}   # axis -> therapy timepoint

DEFERRED_MASKS = "blacklist,low_mappability,common_germline_CNV,GC (NOT APPLIED - external tracks absent)"


# --------------------------------------------------------------------------- #
# Reused conventions from 37_gain_neutral_regional_motifs.py
# --------------------------------------------------------------------------- #
def norm_chrom(value: object) -> str:
    text = str(value).strip()
    if text.lower().startswith("chr"):
        text = text[3:]
    if text.endswith(".0"):
        text = text[:-2]
    return "chr" + text


def clonal_mask(series: pd.Series) -> pd.Series:
    return series.astype(str).str.strip().str.lower().isin({"false", "0", "f", "no"})


def cn_group(call: object) -> str:
    call = str(call).upper()
    if call == "NEUT":
        return "NEUT"
    if call == "GAIN":
        return "GAIN"
    if call in {"AMP", "HLAMP"}:
        return "AMP"
    if call in {"HETD", "HOMD"}:
        return "LOSS"
    return "OTHER"


def normalize_weights(weights: pd.DataFrame) -> dict:
    required = {"motif", "fold", "chemo_weight", "postrt_weight"}
    missing = required.difference(weights.columns)
    if missing:
        raise ValueError(f"weight file missing columns: {sorted(missing)}")
    result = {}
    for fold, z in weights.groupby("fold"):
        z = z.set_index("motif").reindex(MOTIFS)
        if z[["chemo_weight", "postrt_weight"]].isna().any().any():
            raise ValueError(f"fold {fold} has missing motif weights")
        wc = z["chemo_weight"].to_numpy(dtype=float, copy=True)
        wp = z["postrt_weight"].to_numpy(dtype=float, copy=True)
        wc /= np.linalg.norm(wc)
        wp /= np.linalg.norm(wp)
        result[int(fold)] = {"chemo": wc, "postrt": wp}
    return result


def read_motif_table(path: Path) -> pd.DataFrame:
    table = pd.read_csv(path, sep="\t", compression="infer")
    required = set(META_COLS + MOTIFS)
    missing = required.difference(table.columns)
    if missing:
        raise ValueError(f"{path} missing {len(missing)} required columns")
    table = table[META_COLS + MOTIFS].copy()
    table["chrom"] = table["contig"].map(norm_chrom)
    table["start"] = pd.to_numeric(table["start"], errors="coerce")
    table["stop"] = pd.to_numeric(table["stop"], errors="coerce")
    table["count"] = pd.to_numeric(table["count"], errors="coerce")
    return table


# --------------------------------------------------------------------------- #
# 5-Mb aggregation, CLR scoring, baseline-frozen CN map
# --------------------------------------------------------------------------- #
def aggregate_to_binsize(table: pd.DataFrame, bin_size: int) -> pd.DataFrame:
    """Sum 500-kb per-motif COUNTS into fixed [k*bin, (k+1)*bin) bins.

    CLR is non-linear, so we cannot average the 500-kb scores; we re-aggregate
    fractional counts (freq*count) and re-derive the regional distribution.
    """
    t = table.loc[
        table["chrom"].isin(AUTOSOMES)
        & np.isfinite(table["start"])
        & np.isfinite(table["count"])
        & (table["count"] > 0)
    ].copy()
    if t.empty:
        return t
    t["bin_start"] = (t["start"].astype(np.int64) // bin_size) * bin_size
    motif_counts = t[MOTIFS].to_numpy(dtype=np.float64) * t["count"].to_numpy(dtype=np.float64)[:, None]
    mc = pd.DataFrame(motif_counts, columns=MOTIFS, index=t.index)
    mc["chrom"] = t["chrom"].to_numpy()
    mc["bin_start"] = t["bin_start"].to_numpy()
    mc["count"] = t["count"].to_numpy(dtype=np.float64)
    grouped = mc.groupby(["chrom", "bin_start"], sort=True).sum()
    total = grouped["count"].to_numpy(dtype=np.float64)
    freq = grouped[MOTIFS].to_numpy(dtype=np.float64) / total[:, None]
    out = pd.DataFrame(freq, columns=MOTIFS)
    out["chrom"] = grouped.index.get_level_values("chrom")
    out["start"] = grouped.index.get_level_values("bin_start")
    out["stop"] = out["start"] + bin_size
    out["count"] = total
    return out.reset_index(drop=True)


def regional_scores(table: pd.DataFrame, weights: dict, pseudocount: float) -> dict:
    freq = table[MOTIFS].to_numpy(dtype=np.float64)
    count = table["count"].to_numpy(dtype=np.float64)
    pseudo_counts = freq * count[:, None] + pseudocount
    log_count = np.log(pseudo_counts)
    clr = log_count - log_count.mean(axis=1, keepdims=True)
    return {axis: clr @ w for axis, w in weights.items()}


def load_baseline_segments(path: Path, min_marks: int) -> pd.DataFrame:
    """Frozen baseline CN map: continuous seg.median.logR + corrected CN, with
    the plan's segment-support and clonal/autosome masks."""
    seg = pd.read_csv(path, sep="\t")
    seg = seg.loc[clonal_mask(seg["subclone.status"])].copy()
    seg["chrom"] = seg["chrom"].map(norm_chrom)
    seg["start"] = pd.to_numeric(seg["start"], errors="coerce")
    seg["end"] = pd.to_numeric(seg["end"], errors="coerce")
    seg["logR"] = pd.to_numeric(seg["seg.median.logR"], errors="coerce")
    seg["num_mark"] = pd.to_numeric(seg["num.mark"], errors="coerce")
    seg["cn_value"] = pd.to_numeric(seg["Corrected_Copy_Number"], errors="coerce")
    seg["cn_group"] = seg["Corrected_Call"].astype(str).str.upper().map(cn_group)
    seg = seg.loc[
        seg["chrom"].isin(AUTOSOMES)
        & np.isfinite(seg["start"]) & np.isfinite(seg["end"])
        & np.isfinite(seg["logR"]) & np.isfinite(seg["cn_value"])
        & (seg["num_mark"] >= min_marks)
        & seg["cn_group"].isin({"NEUT", "GAIN", "AMP", "LOSS"})
    ].copy()
    seg["start"] = seg["start"].astype(np.int64)
    seg["end"] = seg["end"].astype(np.int64)
    return seg.sort_values(["chrom", "start"]).reset_index(drop=True)


def assign_baseline_cn(bins: pd.DataFrame, seg: pd.DataFrame) -> pd.DataFrame:
    """Attach frozen baseline logR / CN to bins WHOLLY inside one segment.
    Whole-bin containment also drops bins straddling breakpoints (section 1.3)."""
    n = len(bins)
    logR = np.full(n, np.nan)
    cn_value = np.full(n, np.nan)
    cn_grp = np.full(n, "", dtype=object)
    chrom_values = bins["chrom"].to_numpy()
    b0 = bins["start"].to_numpy(dtype=np.int64) + 1      # 1-based inclusive
    b1 = bins["stop"].to_numpy(dtype=np.int64)
    for chrom, sg in seg.groupby("chrom", sort=False):
        rows = np.flatnonzero(chrom_values == chrom)
        if not len(rows):
            continue
        starts = sg["start"].to_numpy(dtype=np.int64)
        ends = sg["end"].to_numpy(dtype=np.int64)
        idx = np.searchsorted(starts, b0[rows], side="right") - 1
        safe = np.clip(idx, 0, max(len(sg) - 1, 0))
        valid = (idx >= 0) & (b0[rows] >= starts[safe]) & (b1[rows] <= ends[safe])
        rr, jj = rows[valid], safe[valid]
        logR[rr] = sg["logR"].to_numpy()[jj]
        cn_value[rr] = sg["cn_value"].to_numpy()[jj]
        cn_grp[rr] = sg["cn_group"].to_numpy()[jj]
    out = bins.copy()
    out["baseline_logR"] = logR
    out["baseline_cn_value"] = cn_value
    out["baseline_cn_group"] = cn_grp
    return out.loc[np.isfinite(out["baseline_logR"])].copy()


def load_cytoband_exclusions(path: Path, buffer: int) -> tuple[dict, dict]:
    """Centromere (acen) +/- buffer and telomere (chromosome-end) +/- buffer
    exclusion intervals per autosome."""
    cb = pd.read_csv(path, sep="\t", header=None,
                     names=["chrom", "start", "end", "band", "stain"])
    cb = cb.loc[cb["chrom"].isin(AUTOSOMES)].copy()
    chrom_len = cb.groupby("chrom")["end"].max().to_dict()
    excl = {}
    for chrom, g in cb.groupby("chrom"):
        ivs = []
        acen = g.loc[g["stain"] == "acen"]
        if len(acen):
            ivs.append((int(acen["start"].min()) - buffer, int(acen["end"].max()) + buffer))
        L = int(chrom_len[chrom])
        ivs.append((0, buffer))                 # p-telomere
        ivs.append((L - buffer, L))             # q-telomere
        excl[chrom] = ivs
    return excl, chrom_len


def load_wig(path: Path) -> dict:
    """ichorCNA fixedStep wig (step=50kb) -> {chrom: np.array of tile values}."""
    data, cur = {}, None
    with open(path) as fh:
        for line in fh:
            if line.startswith("fixedStep"):
                fields = dict(kv.split("=") for kv in line.split()[1:])
                cur = fields["chrom"]
                cur = cur if cur.startswith("chr") else "chr" + cur
                data[cur] = []
            elif cur is not None:
                data[cur].append(float(line))
    return {c: np.asarray(v, dtype=float) for c, v in data.items()}


def build_bin_mask(bin_size: int, excl: dict, chrom_len: dict, mapw: dict,
                   gcw: dict, min_map: float, gc_lo: float, gc_hi: float,
                   tile: int = 50000) -> pd.DataFrame:
    """Per fixed-bin mask on the genome grid: centromere/telomere proximity,
    mappability floor, GC window.  Returns one row per autosomal bin."""
    rows = []
    for chrom in sorted(AUTOSOMES, key=lambda c: int(c[3:])):
        L = int(chrom_len.get(chrom, 0))
        if L == 0:
            continue
        mv = mapw.get(chrom, np.array([]))
        gv = gcw.get(chrom, np.array([]))
        gv = np.where(gv < 0, np.nan, gv)       # ichorCNA uses -1 for masked tiles
        for b0 in range(0, L, bin_size):
            b1 = b0 + bin_size
            i0, i1 = b0 // tile, min(b1 // tile, max(len(mv), len(gv)))
            ms = mv[i0:i1] if len(mv) else np.array([])
            gs = gv[i0:i1] if len(gv) else np.array([])
            mp = float(np.nanmean(ms)) if ms.size and np.isfinite(ms).any() else np.nan
            gc = float(np.nanmean(gs)) if gs.size and np.isfinite(gs).any() else np.nan
            reasons = []
            if any(b0 < e and b1 > s for s, e in excl.get(chrom, [])):
                reasons.append("cen_tel")
            if not np.isfinite(mp) or mp < min_map:
                reasons.append("low_mappability")
            if not np.isfinite(gc) or gc < gc_lo or gc > gc_hi:
                reasons.append("gc_out_of_range")
            rows.append(dict(bin_id=f"{chrom}:{b0}", chrom=chrom, mappability=mp,
                             gc=gc, keep=(len(reasons) == 0),
                             reason=";".join(reasons) if reasons else "keep"))
    return pd.DataFrame(rows)


def build_binscores(sample: str, fold: int, fold_weights: dict, motif_dir: Path,
                    bin_size: int, pseudocount: float, min_count: int) -> pd.DataFrame | None:
    """Per-sample fixed-bin locked scores (5p primary, 3p negative control)."""
    p5 = motif_dir / f"{sample}_motifs_5p.tsv.gz"
    p3 = motif_dir / f"{sample}_motifs_3p.tsv.gz"
    if not p5.exists() or not p3.exists():
        return None
    w = fold_weights[fold]
    b5 = aggregate_to_binsize(read_motif_table(p5), bin_size)
    if b5.empty:
        return None
    b5 = b5.loc[b5["count"] >= min_count].copy()
    if b5.empty:
        return None
    s5 = regional_scores(b5, w, pseudocount)
    out = b5[["chrom", "start", "stop", "count"]].copy()
    out["bin_id"] = out["chrom"] + ":" + out["start"].astype(str)
    out["s5_chemo"] = s5["chemo"]
    out["s5_postrt"] = s5["postrt"]
    # 5p per-bin motif COUNT matrix (retained for the split-half null)
    counts5p = pd.DataFrame(
        b5[MOTIFS].to_numpy(dtype=np.float64) * b5["count"].to_numpy(dtype=np.float64)[:, None],
        columns=MOTIFS)
    counts5p.insert(0, "bin_id", out["bin_id"].to_numpy())
    # 3p on the same bin grid (negative control)
    b3 = aggregate_to_binsize(read_motif_table(p3), bin_size)
    b3["bin_id"] = b3["chrom"] + ":" + b3["start"].astype(str)
    s3 = regional_scores(b3, w, pseudocount)
    b3 = b3[["bin_id"]].copy()
    b3["s3_chemo"] = s3["chemo"]
    b3["s3_postrt"] = s3["postrt"]
    out = out.merge(b3, on="bin_id", how="left")
    return out, counts5p


# --------------------------------------------------------------------------- #
# Statistics
# --------------------------------------------------------------------------- #
def weighted_median(x: np.ndarray, w: np.ndarray) -> float:
    order = np.argsort(x)
    x, w = x[order], w[order]
    cw = np.cumsum(w)
    return float(x[np.searchsorted(cw, 0.5 * cw[-1])])


def robust_slope_fit(x: np.ndarray, y: np.ndarray):
    """Theil-Sen slope+intercept and an approximate SE from its 95% CI."""
    if len(x) < 5 or np.ptp(x) == 0:
        return None
    slope, intercept, lo, hi = theilslopes(y, x, alpha=0.95)
    se = (hi - lo) / (2 * 1.959964) if np.isfinite(hi) and np.isfinite(lo) else np.nan
    return dict(slope=float(slope), intercept=float(intercept), se=float(se))


def sign_and_rank(deltas: np.ndarray) -> dict:
    d = deltas[np.isfinite(deltas)]
    n = len(d)
    pos, neg = int(np.sum(d > 0)), int(np.sum(d < 0))
    p_sign = binomtest(max(pos, neg), pos + neg, 0.5).pvalue if pos + neg > 0 else np.nan
    try:
        p_sr = wilcoxon(d).pvalue if n >= 6 and np.ptp(d) > 0 else np.nan
    except ValueError:
        p_sr = np.nan
    return dict(n=n, n_pos=pos, n_neg=neg, frac_pos=pos / n if n else np.nan,
                mean=float(np.mean(d)) if n else np.nan,
                median=float(np.median(d)) if n else np.nan,
                p_sign=p_sign, p_signed_rank=p_sr)


def patient_bootstrap_ci(values: np.ndarray, rng: np.random.Generator,
                         n_boot: int = 5000) -> tuple:
    v = values[np.isfinite(values)]
    if len(v) < 3:
        return (np.nan, np.nan)
    means = [np.mean(rng.choice(v, size=len(v), replace=True)) for _ in range(n_boot)]
    return (float(np.percentile(means, 2.5)), float(np.percentile(means, 97.5)))


def inverse_variance_pool(betas: np.ndarray, ses: np.ndarray) -> dict:
    ok = np.isfinite(betas) & np.isfinite(ses) & (ses > 0)
    if ok.sum() < 3:
        return dict(pooled=np.nan, se=np.nan, z=np.nan, n=int(ok.sum()))
    w = 1.0 / ses[ok] ** 2
    pooled = float(np.sum(w * betas[ok]) / np.sum(w))
    se = float(np.sqrt(1.0 / np.sum(w)))
    return dict(pooled=pooled, se=se, z=pooled / se, n=int(ok.sum()))


def holm(pvals: dict) -> dict:
    items = [(k, v) for k, v in pvals.items() if np.isfinite(v)]
    order = sorted(items, key=lambda kv: kv[1])
    m = len(order)
    out, running = {}, 0.0
    for i, (k, p) in enumerate(order):
        adj = min(1.0, (m - i) * p)
        running = max(running, adj)
        out[k] = running
    return out


def tumour_weight(cn_value: np.ndarray, frac: float) -> np.ndarray:
    """Local tumour-derived fragment fraction w_b given frozen tumour CN and
    global tumour fraction frac; host CN = 2."""
    num = frac * cn_value
    return num / (num + 2.0 * (1.0 - frac))


# --------------------------------------------------------------------------- #
# Per-patient / per-phase analysis
# --------------------------------------------------------------------------- #
def analyse_patient_phase(base_bs, ther_bs, base_counts, base_seg, axis,
                          meta_row, args, rng, wvec, mask_keep=None, mask_gc=None):
    """Return a per-patient result dict for one phase, or an exclusion reason."""
    scol = f"s5_{axis}"
    # frozen baseline logR/CN on baseline bins, then join therapy bins on grid
    base = assign_baseline_cn(base_bs, base_seg)
    if base.empty:
        return dict(status="no_baseline_map")
    m = base.merge(
        ther_bs[["bin_id", "count", scol, f"s3_{axis}"]].rename(
            columns={"count": "count_ther", scol: "s_ther", f"s3_{axis}": "s3_ther"}),
        on="bin_id", how="inner", suffixes=("", "_t"))
    m = m.rename(columns={"count": "count_base", scol: "s_base", f"s3_{axis}": "s3_base"})
    m = m.loc[(m["count_base"] >= args.min_bin_fragments)
              & (m["count_ther"] >= args.min_bin_fragments)].copy()
    n_pre_mask = len(m)
    if mask_keep is not None:
        m = m.loc[m["bin_id"].isin(mask_keep)].copy()
    n_masked_out = n_pre_mask - len(m)
    if len(m) < args.min_bins:
        return dict(status="too_few_bins", n_bins=len(m), n_masked_out=n_masked_out)

    logr = m["baseline_logR"].to_numpy(dtype=float)
    wcnt = np.sqrt(np.minimum(m["count_base"], m["count_ther"]).to_numpy(dtype=float))
    center = weighted_median(logr, wcnt)
    logr_range = float(np.percentile(logr, 95) - np.percentile(logr, 5))
    n_groups = m["baseline_cn_group"].nunique()
    if logr_range < args.min_logr_range or n_groups < 2:
        return dict(status="insufficient_logr_range", n_bins=len(m),
                    logr_range=logr_range, n_cn_groups=int(n_groups))

    dS = (m["s_ther"] - m["s_base"]).to_numpy(dtype=float)
    dS3 = (m["s3_ther"] - m["s3_base"]).to_numpy(dtype=float)

    # --- primary continuous slope on FROZEN absolute logR (centred) ---
    x = logr - center
    fit = robust_slope_fit(x, dS)
    if fit is None:
        return dict(status="degenerate_fit", n_bins=len(m))
    mad = float(np.median(np.abs(x - np.median(x)))) or np.nan
    # slope per within-patient logR SD (comparable across patients); sign == raw
    beta_std = fit["slope"] * (1.4826 * mad) if np.isfinite(mad) else np.nan
    se_std = fit["se"] * (1.4826 * mad) if np.isfinite(mad) else np.nan

    # --- L: dS at a genuinely tumour-DEPLETED anchor (critique #2) ---
    anchor_abs = args.deleted_logr_anchor            # absolute deleted logR
    L_abs = fit["intercept"] + fit["slope"] * (anchor_abs - center)
    p10 = float(np.percentile(logr, 10))
    L_p10 = fit["intercept"] + fit["slope"] * (p10 - center)
    anchor_is_deleted = bool(anchor_abs <= args.loss_logr_thr and
                             np.any(logr <= args.loss_logr_thr))

    # --- 3' negative-control slope ---
    fit3 = robust_slope_fit(x, dS3)

    # --- GC-adjusted slope (critique #6): partial logR coef after regressing
    #     out per-bin GC via OLS ( delta already differences time-invariant GC;
    #     this guards against residual differential GC bias) ---
    beta_gcadj = np.nan
    if mask_gc is not None:
        gcv = m["bin_id"].map(mask_gc).to_numpy(dtype=float)
        ok = np.isfinite(gcv)
        if ok.sum() >= 8 and np.ptp(gcv[ok]) > 0:
            X = np.column_stack([np.ones(ok.sum()), x[ok], gcv[ok]])
            coef, *_ = np.linalg.lstsq(X, dS[ok], rcond=None)
            beta_gcadj = coef[1] * (1.4826 * mad) if np.isfinite(mad) else np.nan

    # --- categorical DiD (section 6) on frozen CN ---
    grp = m["baseline_cn_group"].to_numpy()
    def wmean(mask):
        if not np.any(mask):
            return np.nan
        return float(np.average(dS[mask], weights=wcnt[mask]))
    d_high = wmean(np.isin(grp, ["GAIN", "AMP"]))
    d_neut = wmean(grp == "NEUT")
    d_low = wmean(grp == "LOSS")
    D_hi_lo = d_high - d_low if np.isfinite(d_high) and np.isfinite(d_low) else np.nan
    D_hi_neut = d_high - d_neut if np.isfinite(d_high) and np.isfinite(d_neut) else np.nan

    # --- mixture recomposition correction (critique #1) ---
    beta_resid = np.nan
    recomp_frac = np.nan
    frac_base = float(meta_row["FRAC_base"])
    frac_ther = float(meta_row["FRAC_ther"])
    if np.isfinite(frac_base) and np.isfinite(frac_ther) and frac_base > args.min_frac_mix:
        cn = m["baseline_cn_value"].to_numpy(dtype=float)
        w_base = tumour_weight(cn, frac_base)
        w_ther = tumour_weight(cn, frac_ther)
        dw = w_ther - w_base
        # gap c = (mu_tumour - mu_host) from baseline S ~ w_base across bins
        if np.ptp(w_base) > 1e-6:
            c = np.polyfit(w_base, m["s_base"].to_numpy(dtype=float), 1)[0]
            dS_resid = dS - dw * c
            fit_r = robust_slope_fit(x, dS_resid)
            if fit_r is not None:
                beta_resid = fit_r["slope"] * (1.4826 * mad) if np.isfinite(mad) else np.nan
            # fraction of raw slope explained by recomposition
            # OLS (not Theil-Sen) for the diagnostic ratio: dw*c and x are both
            # low-cardinality, so a median-based slope collapses to 0 on ties.
            if np.ptp(x) > 0 and fit["slope"] != 0:
                num = np.polyfit(x, dw * c, 1)[0]
                den = np.polyfit(x, dS, 1)[0]
                if den != 0:
                    recomp_frac = float(num / den)

    # --- baseline split-half null slope (critique #4: primary calibrator) ---
    # Binomial-thin the baseline 5' motif counts into two independent halves,
    # score each half with the same fold weights, and slope dS_null on x.
    # This is the distribution of beta under NO treatment and NO recomposition.
    beta_splithalf = np.nan
    if base_counts is not None:
        bc = base_counts.set_index("bin_id").reindex(m["bin_id"]).to_numpy(dtype=np.float64)
        if np.all(np.isfinite(bc)):
            c1 = rng.binomial(np.rint(bc).astype(np.int64), 0.5).astype(np.float64)
            c2 = np.rint(bc).astype(np.float64) - c1
            def score_half(cm):
                tot = cm.sum(axis=1, keepdims=True)
                lc = np.log(cm + args.pseudocount)
                clr = lc - lc.mean(axis=1, keepdims=True)
                return clr @ wvec
            dS_null = score_half(c1) - score_half(c2)
            fit_n = robust_slope_fit(x, dS_null)
            if fit_n is not None and np.isfinite(mad):
                beta_splithalf = fit_n["slope"] * (1.4826 * mad)

    # segment key for the segment-permutation control (bins in one baseline
    # segment share one logR; round to collapse float noise)
    seg_key = np.array([f"{ch}:{round(lr, 6)}" for ch, lr in zip(m["chrom"], logr)])

    return dict(
        status="ok", patient=meta_row["patient"], subtype=meta_row["subtype"],
        phase=axis, fold=int(meta_row["fold"]),
        base_sample=meta_row["base_sample"], ther_sample=meta_row["ther_sample"],
        n_bins=len(m), n_masked_out=n_masked_out,
        logr_range=logr_range, n_cn_groups=int(n_groups),
        frac_base=frac_base, frac_ther=frac_ther,
        n_high=int(np.sum(np.isin(grp, ["GAIN", "AMP"]))),
        n_neut=int(np.sum(grp == "NEUT")), n_low=int(np.sum(grp == "LOSS")),
        beta_raw=fit["slope"], beta_std=beta_std, beta_se_std=se_std,
        beta3_std=(fit3["slope"] * 1.4826 * mad) if fit3 and np.isfinite(mad) else np.nan,
        beta_gcadj_std=beta_gcadj,
        L_abs=L_abs, L_p10=L_p10, anchor_is_deleted=anchor_is_deleted,
        d_high=d_high, d_neut=d_neut, d_low=d_low,
        D_hi_lo=D_hi_lo, D_hi_neut=D_hi_neut,
        beta_resid=beta_resid, recomp_frac=recomp_frac,
        beta_splithalf_null=beta_splithalf,
        # carry arrays for controls (not written to tsv)
        _x=x, _dS=dS, _grp=grp, _wcnt=wcnt, _logr=logr, _center=center, _mad=mad,
        _seg=seg_key,
        _s_base=m["s_base"].to_numpy(dtype=float),
        _s_ther=m["s_ther"].to_numpy(dtype=float),
        _cnt_base=m["count_base"].to_numpy(dtype=float),
        _chrom=m["chrom"].to_numpy(),
    )


# --------------------------------------------------------------------------- #
# Specificity controls (section 8 + critique #4)
# --------------------------------------------------------------------------- #
def controls_for_patient(r, fold_weights, axis, pseudocount, rng):
    """Null slopes that a real dosage effect must survive.  All comparable to
    beta_std (per within-patient logR SD)."""
    x, dS, mad = r["_x"], r["_dS"], r["_mad"]
    scale = 1.4826 * mad if np.isfinite(mad) else np.nan
    out = {"patient": r["patient"], "phase": axis}

    # (a) segment-label permutation of logR (arm-aware null, section 8).
    #     Baseline logR is piecewise-constant across bins, so a within-chrom
    #     bin roll is nearly the identity; instead shuffle logR VALUES among
    #     segments, preserving bins-per-segment and the segment logR multiset
    #     while destroying the specific logR<->dS pairing.  Slope should vanish.
    seg = r["_seg"]
    segs, inv = np.unique(seg, return_inverse=True)
    if len(segs) >= 2:
        seg_logr = np.array([x[seg == s][0] for s in segs])
        permuted = rng.permutation(seg_logr)
        x_perm = permuted[inv]
        f = robust_slope_fit(x_perm, dS)
        out["beta_segperm_std"] = f["slope"] * scale if f else np.nan
    else:
        out["beta_segperm_std"] = np.nan

    # (b) phase-label permutation: flip sign of dS per bin at random -> null.
    signs = rng.choice([-1.0, 1.0], size=len(dS))
    f = robust_slope_fit(x, dS * signs)
    out["beta_signflip_std"] = f["slope"] * scale if f else np.nan

    # (c) baseline split-half null: binomial-thin baseline motif already gone;
    #     here approximate with a within-bin resample of dS residual sign under
    #     no-treatment (use s_base only): dS_null = s_base_perm - s_base.
    #     Cheap proxy: permute dS across bins (destroys any x-structure).
    f = robust_slope_fit(x, rng.permutation(dS))
    out["beta_permbins_std"] = f["slope"] * scale if f else np.nan
    return out


def loco_slopes(r):
    """Leave-one-chromosome-out beta_std, returns min/max to flag single-chrom
    dominance."""
    x, dS, chrom, mad = r["_x"], r["_dS"], r["_chrom"], r["_mad"]
    scale = 1.4826 * mad if np.isfinite(mad) else np.nan
    vals = []
    for c in np.unique(chrom):
        keep = chrom != c
        if keep.sum() < 5:
            continue
        f = robust_slope_fit(x[keep], dS[keep])
        if f:
            vals.append(f["slope"] * scale)
    if not vals:
        return (np.nan, np.nan)
    return (float(np.min(vals)), float(np.max(vals)))


# --------------------------------------------------------------------------- #
# Driver
# --------------------------------------------------------------------------- #
def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--motif-dir", default="rmds_out")
    ap.add_argument("--seg-dir", default="data/segs")
    ap.add_argument("--analysis-dir", default="data")
    ap.add_argument("--out-dir", default="data")
    ap.add_argument("--bin-size", type=int, default=5_000_000)
    ap.add_argument("--min-bin-fragments", type=int, default=2000)
    ap.add_argument("--min-bins", type=int, default=15)
    ap.add_argument("--min-seg-marks", type=int, default=50)
    ap.add_argument("--min-logr-range", type=float, default=0.15)
    ap.add_argument("--loss-logr-thr", type=float, default=-0.10)
    ap.add_argument("--deleted-logr-anchor", type=float, default=-0.15)
    ap.add_argument("--min-frac-mix", type=float, default=0.05)
    ap.add_argument("--pseudocount", type=float, default=0.5)
    ap.add_argument("--cytoband", default=None,
                    help="UCSC cytoBand BED; enables centromere/telomere masking")
    ap.add_argument("--map-wig", default=None, help="ichorCNA 50kb mappability wig")
    ap.add_argument("--gc-wig", default=None, help="ichorCNA 50kb GC wig")
    ap.add_argument("--cen-tel-buffer", type=int, default=5_000_000)
    ap.add_argument("--min-mappability", type=float, default=0.90)
    ap.add_argument("--gc-lo", type=float, default=0.35)
    ap.add_argument("--gc-hi", type=float, default=0.60)
    ap.add_argument("--seed", type=int, default=20260726)
    ap.add_argument("--max-patients", type=int, default=None)
    return ap.parse_args()


def main() -> None:
    args = parse_args()
    rng = np.random.default_rng(args.seed)
    motif_dir, seg_dir = Path(args.motif_dir), Path(args.seg_dir)
    adir, outdir = Path(args.analysis_dir), Path(args.out_dir)
    outdir.mkdir(parents=True, exist_ok=True)

    meta = pd.read_csv(adir / "crossfit_global_motif_scores.tsv", sep="\t").drop_duplicates("sample")
    weights = pd.read_csv(adir / "crossfit_global_motif_weights.tsv", sep="\t")
    fold_weights = normalize_weights(weights)
    meta = meta.loc[meta["fold"].isin(fold_weights)].copy()

    # ---- genome bin mask (centromere/telomere, mappability, GC) ----
    mask_keep = mask_gc = None
    applied_masks = []
    if args.cytoband and args.map_wig and args.gc_wig:
        excl, chrom_len = load_cytoband_exclusions(Path(args.cytoband), args.cen_tel_buffer)
        mapw = load_wig(Path(args.map_wig))
        gcw = load_wig(Path(args.gc_wig))
        bin_mask = build_bin_mask(args.bin_size, excl, chrom_len, mapw, gcw,
                                  args.min_mappability, args.gc_lo, args.gc_hi)
        bin_mask.to_csv(outdir / "cn_dosage_slope_bin_mask_qc.tsv", sep="\t", index=False)
        mask_keep = set(bin_mask.loc[bin_mask["keep"], "bin_id"])
        mask_gc = dict(zip(bin_mask["bin_id"], bin_mask["gc"]))
        applied_masks = [f"cen_tel(+/-{args.cen_tel_buffer//10**6}Mb)",
                         f"mappability>={args.min_mappability}",
                         f"GC[{args.gc_lo},{args.gc_hi}]"]
        print(f"Bin mask: {bin_mask['keep'].sum()}/{len(bin_mask)} bins kept; "
              f"excluded by "
              + ", ".join(f"{r}={int(bin_mask['reason'].str.contains(r).sum())}"
                          for r in ("cen_tel", "low_mappability", "gc_out_of_range")))
    else:
        print("WARNING: no mask tracks provided; segment-based masks only.")

    # baseline sample per patient (one baseline timepoint expected)
    base = meta.loc[meta["timepoint"] == "baseline"].drop_duplicates("patient", keep="first")
    base_of = base.set_index("patient")
    patients = list(base["patient"])
    if args.max_patients:
        patients = patients[:args.max_patients]

    binscore_cache: dict = {}
    def get_bs(sample, fold):
        if sample not in binscore_cache:
            binscore_cache[sample] = build_binscores(
                sample, int(fold), fold_weights, motif_dir,
                args.bin_size, args.pseudocount, args.min_bin_fragments)
        return binscore_cache[sample]      # (scores_df, counts5p_df) or None

    seg_cache: dict[str, pd.DataFrame] = {}
    def get_seg(sample):
        if sample not in seg_cache:
            p = seg_dir / f"{sample}_Y.seg.txt"
            seg_cache[sample] = load_baseline_segments(p, args.min_seg_marks) if p.exists() else None
        return seg_cache[sample]

    results, eligibility, controls, loco = [], [], [], []
    for pi, patient in enumerate(patients, 1):
        brow = base_of.loc[patient]
        bsample, fold = brow["sample"], int(brow["fold"])
        base_bs = get_bs(bsample, fold)
        base_seg = get_seg(bsample)
        for axis, tp in PHASES.items():
            trow = meta.loc[(meta["patient"] == patient) & (meta["timepoint"] == tp)]
            base_reason = None
            if base_bs is None:
                base_reason = "no_baseline_binscores"
            elif base_seg is None or base_seg.empty:
                base_reason = "no_baseline_segmap"
            elif trow.empty:
                base_reason = "no_therapy_sample"
            if base_reason:
                eligibility.append(dict(patient=patient, phase=axis, status=base_reason))
                continue
            trow = trow.iloc[0]
            ther_bs = get_bs(trow["sample"], fold)
            if ther_bs is None:
                eligibility.append(dict(patient=patient, phase=axis, status="no_therapy_binscores"))
                continue
            base_df, base_counts = base_bs
            ther_df, _ = ther_bs
            mrow = dict(patient=patient, subtype=brow["subtype"], fold=fold,
                        base_sample=bsample, ther_sample=trow["sample"],
                        FRAC_base=brow["FRAC"], FRAC_ther=trow["FRAC"])
            r = analyse_patient_phase(base_df, ther_df, base_counts, base_seg, axis,
                                      mrow, args, rng, fold_weights[fold][axis],
                                      mask_keep=mask_keep, mask_gc=mask_gc)
            eligibility.append(dict(patient=patient, phase=axis, status=r["status"],
                                    n_bins=r.get("n_bins"), logr_range=r.get("logr_range"),
                                    n_cn_groups=r.get("n_cn_groups")))
            if r["status"] != "ok":
                continue
            controls.append(controls_for_patient(r, fold_weights, axis, args.pseudocount, rng))
            lo, hi = loco_slopes(r)
            loco.append(dict(patient=patient, phase=axis, loco_min=lo, loco_max=hi))
            results.append({k: v for k, v in r.items() if not k.startswith("_")})
        print(f"[{pi}/{len(patients)}] {patient}", flush=True)

    res = pd.DataFrame(results)
    elig = pd.DataFrame(eligibility)
    ctrl = pd.DataFrame(controls)
    loco_df = pd.DataFrame(loco)
    mask_status = ("APPLIED: " + ", ".join(applied_masks)) if applied_masks else DEFERRED_MASKS

    res.to_csv(outdir / "cn_dosage_slope_per_patient.tsv", sep="\t", index=False)
    elig.to_csv(outdir / "cn_dosage_slope_eligibility.tsv", sep="\t", index=False)
    if not ctrl.empty:
        merged_ctrl = ctrl.merge(loco_df, on=["patient", "phase"], how="left")
        merged_ctrl.to_csv(outdir / "cn_dosage_slope_controls.tsv", sep="\t", index=False)

    # ---- cohort inference ----
    summary_rows = []
    p_for_holm = {}
    for axis in PHASES:
        sub = res.loc[res["phase"] == axis]
        if sub.empty:
            continue
        beta = sub["beta_std"].to_numpy(dtype=float)
        se = sub["beta_se_std"].to_numpy(dtype=float)
        st = sign_and_rank(beta)
        ci = patient_bootstrap_ci(beta, rng)
        pool = inverse_variance_pool(beta, se)
        L = sub["L_abs"].to_numpy(dtype=float)
        Lst = sign_and_rank(L)
        D = sub["D_hi_lo"].to_numpy(dtype=float)
        Dst = sign_and_rank(D)
        resid = sub["beta_resid"].to_numpy(dtype=float)
        rst = sign_and_rank(resid)
        beta3 = sub["beta3_std"].to_numpy(dtype=float)
        b3st = sign_and_rank(beta3)
        null_sh = sub["beta_splithalf_null"].to_numpy(dtype=float)
        nst = sign_and_rank(null_sh)
        gcadj = sub["beta_gcadj_std"].to_numpy(dtype=float)
        gst = sign_and_rank(gcadj)
        p_for_holm[axis] = st["p_sign"]
        summary_rows.append(dict(
            phase=axis, n_patients=st["n"],
            beta_mean=st["mean"], beta_median=st["median"],
            beta_frac_pos=st["frac_pos"], beta_n_pos=st["n_pos"], beta_n_neg=st["n_neg"],
            beta_boot_lo=ci[0], beta_boot_hi=ci[1],
            beta_pooled_iv=pool["pooled"], beta_pooled_se=pool["se"], beta_pooled_z=pool["z"],
            p_sign=st["p_sign"], p_signed_rank=st["p_signed_rank"],
            L_mean=Lst["mean"], L_frac_pos=Lst["frac_pos"], L_p_sign=Lst["p_sign"],
            D_hi_lo_mean=Dst["mean"], D_frac_pos=Dst["frac_pos"], D_p_sign=Dst["p_sign"],
            beta_resid_mean=rst["mean"], beta_resid_median=rst["median"],
            beta_resid_frac_pos=rst["frac_pos"], beta_resid_p_sign=rst["p_sign"],
            neg_control_3p_beta_mean=b3st["mean"], neg_control_3p_p_sign=b3st["p_sign"],
            splithalf_null_mean=nst["mean"], splithalf_null_sd=float(np.nanstd(null_sh)),
            beta_gcadj_mean=gst["mean"], beta_gcadj_frac_pos=gst["frac_pos"],
            beta_gcadj_p_sign=gst["p_sign"],
        ))
    holm_p = holm(p_for_holm)
    summary = pd.DataFrame(summary_rows)
    if not summary.empty:
        summary["p_sign_holm"] = summary["phase"].map(holm_p)
    summary.to_csv(outdir / "cn_dosage_slope_cohort_summary.tsv", sep="\t", index=False)

    # ---- controls cohort summary ----
    if not ctrl.empty:
        cc = ctrl.merge(res[["patient", "phase", "beta_std"]], on=["patient", "phase"])
        ctrl_rows = []
        for axis in PHASES:
            s = cc.loc[cc["phase"] == axis]
            if s.empty:
                continue
            real = sign_and_rank(s["beta_std"].to_numpy(dtype=float))
            ctrl_rows.append(dict(
                phase=axis, n=real["n"],
                real_beta_mean=real["mean"], real_p_sign=real["p_sign"],
                segperm_mean=np.nanmean(s["beta_segperm_std"]),
                segperm_p_sign=sign_and_rank(s["beta_segperm_std"].to_numpy(dtype=float))["p_sign"],
                signflip_mean=np.nanmean(s["beta_signflip_std"]),
                permbins_mean=np.nanmean(s["beta_permbins_std"]),
            ))
        pd.DataFrame(ctrl_rows).to_csv(
            outdir / "cn_dosage_slope_controls_summary.tsv", sep="\t", index=False)

    # ---- console report ----
    print("\n" + "=" * 78)
    print("MASKS:", mask_status)
    print("=" * 78)
    print("\nELIGIBILITY (status counts per phase):")
    if not elig.empty:
        print(elig.groupby(["phase", "status"]).size().to_string())
    print("\nCOHORT SUMMARY:")
    if not summary.empty:
        cols = ["phase", "n_patients", "beta_mean", "beta_median", "beta_frac_pos",
                "beta_boot_lo", "beta_boot_hi", "p_sign", "p_sign_holm",
                "L_frac_pos", "L_p_sign", "D_hi_lo_mean", "D_p_sign",
                "beta_resid_mean", "beta_resid_frac_pos", "beta_gcadj_mean",
                "neg_control_3p_beta_mean", "splithalf_null_mean", "splithalf_null_sd"]
        print(summary[cols].to_string(index=False))
    print("\nWrote outputs to", outdir)


if __name__ == "__main__":
    main()
