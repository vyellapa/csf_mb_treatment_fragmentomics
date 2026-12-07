#!/usr/bin/env python3
"""Figures for the CSF cfDNA therapy-fragmentomics manuscript.
Every panel is drawn from a committed table in data/. No values are hard-coded except
labels. Timepoints are shown in SJMB03 treatment order: post-operative baseline,
post-radiotherapy (before chemotherapy), mid-chemotherapy (after two cycles), end of
therapy, off-therapy surveillance."""
import itertools, warnings
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy import stats
warnings.filterwarnings("ignore")

# Paths are relative to the package root; run as:  python3 scripts/make_figures.py
R = Path("data"); FIG = Path("figures"); FIG.mkdir(parents=True, exist_ok=True)
FRAG = Path("data")

# ---- design tokens (validated categorical palette; see dataviz skill) ----
BLUE, ORANGE, AQUA, YELLOW = "#2a78d6", "#eb6834", "#1baf7a", "#eda100"
RED, GRAYMID = "#d03b3b", "#b8b7b1"
INK, INK2, MUTED, GRID, AXIS = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
TP_COL = {"baseline": BLUE, "mid-chemo": ORANGE, "post-rt": AQUA}
# end-motif profiles, one colour each in every figure (kept apart from the phase colours above)
PROF_COL = {"P3": "#1c5cab", "P4": "#86b6ef", "P2": GRAYMID, "P1": YELLOW, "P5": RED}
TP_LAB = {"baseline": "Baseline", "mid-chemo": "Mid-chemotherapy", "post-rt": "Post-radiotherapy"}
TP_SHORT = {"baseline": "Baseline", "mid-chemo": "Mid-chemo", "post-rt": "Post-RT"}

mpl.rcParams.update({
    "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
    "font.size": 7.6, "axes.labelsize": 7.8, "axes.titlesize": 8.4,
    "xtick.labelsize": 7.2, "ytick.labelsize": 7.2, "legend.fontsize": 7.2,
    "axes.edgecolor": "black", "axes.linewidth": 0.7, "axes.labelcolor": INK,
    "text.color": INK, "xtick.color": "black", "ytick.color": "black",
    "xtick.major.width": 0.7, "ytick.major.width": 0.7,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "grid.color": GRID, "grid.linewidth": 0.6,
    "legend.frameon": False, "figure.dpi": 220, "savefig.dpi": 600,
    "pdf.fonttype": 42, "ps.fonttype": 42,          # embed TrueType fonts (editable, print-safe)
})

# Every figure saved as .png is also written as a vector .pdf beside it (print quality).
_savefig_png = mpl.figure.Figure.savefig
def _savefig_png_and_pdf(self, fname, *args, **kwargs):
    _savefig_png(self, fname, *args, **kwargs)
    if Path(fname).suffix == ".png":
        kwargs.pop("dpi", None)
        _savefig_png(self, Path(fname).with_suffix(".pdf"), *args, **kwargs)
mpl.figure.Figure.savefig = _savefig_png_and_pdf

def clean(ax, grid="y"):
    ax.spines[["top", "right"]].set_visible(False)
    if grid is True: grid = "both"
    if grid: ax.grid(axis=grid, lw=0.6, color=GRID, zorder=0); ax.set_axisbelow(True)
    return ax

def panel_tag(ax, letter, dx=-0.16, dy=1.06):
    ax.text(dx, dy, letter.lower(), transform=ax.transAxes, fontsize=10, fontweight="bold",
            va="top", ha="left", color=INK)

def box(ax, data, positions, colors, width=0.62, showpts=True, ptsize=4):
    bp = ax.boxplot(data, positions=positions, widths=width, patch_artist=True,
                    showfliers=False, medianprops=dict(color="white", lw=1.4),
                    whiskerprops=dict(color=AXIS, lw=0.8), capprops=dict(color=AXIS, lw=0.8),
                    boxprops=dict(lw=0))
    for p, c in zip(bp["boxes"], colors):
        p.set_facecolor(c); p.set_alpha(0.92)
    if showpts:
        rng = np.random.default_rng(0)
        for d, pos, c in zip(data, positions, colors):
            d = np.asarray(d, float); d = d[np.isfinite(d)]
            x = pos + rng.uniform(-0.16, 0.16, len(d))
            ax.scatter(x, d, s=ptsize, color=INK2, alpha=0.35, lw=0, zorder=3)
    return bp

def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p)
    qq = p[o] * n / np.arange(1, n + 1)
    qq = np.minimum.accumulate(qq[::-1])[::-1]
    out = np.empty(n); out[o] = np.minimum(qq, 1); return out


def wilson(k, n, z=1.96):
    if n == 0: return (np.nan, np.nan)
    p = k / n; d = 1 + z**2 / n
    c = (p + z**2 / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z**2 / (4 * n**2)) / d
    return c - h, c + h

def roc(pos, neg):
    """Empirical ROC + AUC (Mann-Whitney) for scores in pos vs neg."""
    pos, neg = np.asarray(pos, float), np.asarray(neg, float)
    thr = np.unique(np.concatenate([pos, neg]))[::-1]
    tpr = [0.0]; fpr = [0.0]
    for t in thr:
        tpr.append((pos >= t).mean()); fpr.append((neg >= t).mean())
    tpr.append(1.0); fpr.append(1.0)
    allv = np.concatenate([pos, neg]); ranks = pd.Series(allv).rank().values
    auc = (ranks[:len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg))
    return np.array(fpr), np.array(tpr), auc

# ---------------------------------------------------------------- shared data
S = pd.read_csv(R / "crossfit_global_motif_scores.tsv", sep="\t")
TP_ORDER = ["baseline", "post-rt", "mid-chemo", "end-tx", "3m off", "6m off", "9m off",
            "12m off", "15m off", "18m off", "21m off", "27m off"]

def paired(tp, score):
    b = S[S.timepoint == "baseline"].set_index("patient")
    t = S[S.timepoint == tp].set_index("patient")
    j = t.join(b, rsuffix="_b", how="inner")
    j["delta"] = j[score] - j[score + "_b"]
    return j.reset_index()

# Locked score: the mid-chemotherapy weight vector scores both on-treatment contrasts,
# so every panel below reports one score rather than two contrast-specific ones.
PAIR = {"mid-chemo": paired("mid-chemo", "chemo_score"),
        "post-rt": paired("post-rt", "chemo_score")}
for k, v in PAIR.items():
    print(f"{k}: {len(v)} pairs, {(v.delta>0).sum()} up, median {v.delta.median():.2f}")

# ================================================================ FIGURE 1
def figure1():
    fig = plt.figure(figsize=(7.2, 2.9))
    gs = fig.add_gridspec(1, 3, wspace=0.42, width_ratios=[1.05, 2.0, 0.95],
                          left=0.07, right=0.985, top=0.74, bottom=0.2)
    sub_order = ["WNT", "SHH", "G3", "G4"]
    sub_col = dict(zip(sub_order, [BLUE, ORANGE, AQUA, YELLOW]))
    grp = {"baseline": "Baseline", "post-rt": "Post-RT", "mid-chemo": "Mid-chemo",
           "end-tx": "End of\ntreatment"}
    S2 = S.copy()
    S2["grp"] = S2.timepoint.map(lambda t: grp.get(t, "Off\ntreatment"))
    order = ["Baseline", "Post-RT", "Mid-chemo", "End of\ntreatment", "Off\ntreatment"]
    keys = ["baseline", "post-rt", "mid-chemo"]

    # A  library counts by phase and subgroup
    ax = clean(fig.add_subplot(gs[0, 0]))
    ct = S2.pivot_table(index="grp", columns="subtype", values="sample",
                        aggfunc="count").reindex(order).fillna(0)
    bottom = np.zeros(len(order))
    for sb in sub_order:
        v = ct[sb].values if sb in ct else np.zeros(len(order))
        ax.bar(range(len(order)), v, bottom=bottom, color=sub_col[sb], width=0.7,
               label=sb, lw=0.9, edgecolor="white")
        bottom += v
    for i, tot in enumerate(bottom):
        ax.text(i, tot + 3, f"{int(tot)}", ha="center", va="bottom", fontsize=6.8, color=INK2)
    short = ["Baseline", "Post-RT", "Mid-chemo", "End-tx", "Off-tx"]
    ax.set_xticks(range(len(order))); ax.set_xticklabels(short, fontsize=6.6, rotation=30, ha="right")
    ax.set_ylabel("CSF cfDNA libraries"); ax.set_ylim(0, bottom.max() * 1.18)
    ax.legend(ncol=4, loc="lower left", bbox_to_anchor=(-0.02, 1.0), handlelength=0.8,
              handleheight=0.8, columnspacing=0.7, labelspacing=0.2, borderpad=0.1,
              handletextpad=0.4, fontsize=6.5)
    panel_tag(ax, "A", dx=-0.3, dy=1.22)

    # B  fragment-length profiles
    ax = clean(fig.add_subplot(gs[0, 1]), grid=False)
    H = pd.read_csv(R / "fraglen_histogram.tsv", sep="\t")
    H = H.merge(S[["sample", "timepoint"]], on="sample")
    lens = np.array([int(c) for c in H.columns if c.isdigit()])
    M = H[[str(l) for l in lens]].values.astype(float)
    M = M / M.sum(axis=1, keepdims=True)
    for k in keys:
        m = H.timepoint.values == k
        prof = np.nanmedian(M[m], axis=0)
        ax.plot(lens, prof * 100, color=TP_COL[k], lw=1.6, label=f"{TP_LAB[k]} (n={m.sum()})")
    ax.axvline(167, color=MUTED, lw=0.7, ls=":")
    ax.text(171, ax.get_ylim()[1] * 0.04, "167 bp", fontsize=6.4, color=MUTED, va="bottom")
    ax.set_xlim(50, 450); ax.set_xlabel("Fragment length (bp)")
    ax.set_ylabel("Median share of fragments (%)")
    ax.legend(loc="upper right", handlelength=1.3)
    ax.grid(lw=0.6, color=GRID); ax.set_axisbelow(True)
    panel_tag(ax, "B", dx=-0.12, dy=1.22)

    # C  short-fragment share by phase
    ax = clean(fig.add_subplot(gs[0, 2]))
    F = pd.read_csv(R / "fraglen_summary.tsv", sep="\t").merge(S[["sample", "timepoint"]], on="sample")
    box(ax, [F[F.timepoint == k].short_frac.values * 100 for k in keys], [0, 1, 2],
        [TP_COL[k] for k in keys], ptsize=3)
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["Baseline", "Post-\nRT", "Mid-\nchemo"], fontsize=6.6)
    ax.set_ylabel("Fragments < 150 bp (%)")
    panel_tag(ax, "C", dx=-0.32, dy=1.22)

    fig.suptitle("Figure 1.  Serial CSF cell-free DNA cohort and fragment lengths",
                 x=0.07, ha="left", fontsize=9, fontweight="bold", y=0.985)
    fig.savefig(FIG / "fig_cohort.png", bbox_inches="tight")
    plt.close(fig); print("figure1 done")

figure1()


# ================================================================ FIGURE S1
def figure_s1_coverage():
    """Coverage, tumour fraction and duplicate fraction by phase, and the baseline
    relationship between duplicate fraction (a proxy for cfDNA input) and the score."""
    fig = plt.figure(figsize=(5.4, 5.0))
    gs = fig.add_gridspec(2, 2, wspace=0.5, hspace=0.55, left=0.12, right=0.98, top=0.90, bottom=0.10)
    keys = ["baseline", "post-rt", "mid-chemo"]
    DUP = pd.read_csv(R / "dedup_motif_pipeline_correlations.tsv", sep="\t")[
        ["sample", "coordinate_duplicate_fraction"]].rename(columns={"coordinate_duplicate_fraction": "dup"})
    SD = S.merge(DUP, on="sample")

    ax = clean(fig.add_subplot(gs[0, 0]))
    cov = [S[S.timepoint == k].TOTAL_COV.values for k in keys]
    box(ax, cov, [0, 1, 2], [TP_COL[k] for k in keys], ptsize=3)
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["Baseline", "Post-\nRT", "Mid-\nchemo"], fontsize=6.6)
    ax.set_ylabel("Genome coverage (x)"); ax.set_ylim(0, max(np.concatenate(cov)) * 1.05)
    panel_tag(ax, "A", dx=-0.3)

    ax = clean(fig.add_subplot(gs[0, 1]))
    vals = [S[S.timepoint == k].FRAC.values for k in keys]
    box(ax, vals, [0, 1, 2], [TP_COL[k] for k in keys], ptsize=3)
    ax.set_xticks([0, 1, 2])
    ax.set_xticklabels(["Baseline", "Post-\nRT", "Mid-\nchemo"], fontsize=6.6)
    ax.set_ylabel("Tumour fraction"); ax.set_ylim(0, 1.03)
    ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_yticklabels(["0", "0.2", "0.4", "0.6", "0.8", "1.0"])
    panel_tag(ax, "B", dx=-0.34)

    # C duplicate fraction by phase: rises after treatment as cfDNA yield falls
    ax = clean(fig.add_subplot(gs[1, 0]))
    dv = [SD[SD.timepoint == k].dup.values for k in keys]
    box(ax, dv, [0, 1, 2], [TP_COL[k] for k in keys], ptsize=3)
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["Baseline", "Post-\nRT", "Mid-\nchemo"], fontsize=6.6)
    ax.set_ylabel("Coordinate-duplicate fraction"); ax.set_ylim(0, 1.03)
    for i, k in enumerate(keys):
        ax.text(i, 1.0, f"{np.median(dv[i]):.2f}", ha="center", va="top", fontsize=6.2, color=INK2)
    panel_tag(ax, "C", dx=-0.3)

    # D score against duplicate fraction: related among baselines, not among on-treatment samples
    ax = clean(fig.add_subplot(gs[1, 1]), grid=True)
    b = SD[SD.timepoint == "baseline"]
    pb = SD[SD.timepoint.isin(["post-rt", "mid-chemo"])]
    rho_b = stats.spearmanr(b.dup, b.chemo_score).statistic
    rho_pb = stats.spearmanr(pb.dup, pb.chemo_score).statistic
    ax.scatter(pb.dup, pb.chemo_score, s=9, color=GRAYMID, lw=0, alpha=0.8,
               label=f"On-treatment (n = {len(pb)}, ρ = {rho_pb:.2f})")
    ax.scatter(b.dup, b.chemo_score, s=11, color=BLUE, lw=0, alpha=0.85,
               label=f"Baseline (n = {len(b)}, ρ = {rho_b:.2f})")
    ax.set_xlabel("Coordinate-duplicate fraction", fontsize=7.0)
    ax.set_ylabel("Patient-held-out score")
    ax.set_xlim(0, 1.0)
    ax.legend(loc="lower right", fontsize=6.0, handlelength=0.8, markerscale=1.2, labelspacing=0.3)
    panel_tag(ax, "D", dx=-0.34)

    fig.suptitle("Figure S4.  Coverage, tumour fraction and duplicate fraction by phase",
                 x=0.02, ha="left", fontsize=9, fontweight="bold", y=0.98)
    fig.savefig(FIG / "fig_s1_coverage.png", bbox_inches="tight")
    plt.close(fig); print("figure S1 done")

figure_s1_coverage()

# ================================================================ FIGURE 2
def figure2():
    M = pd.read_csv(R / "per_motif_treatment_effects.tsv", sep="\t")
    T = pd.read_csv(R / "nmf_patient_lmm_effects.tsv", sep="\t")
    T = T[T.model == "primary"]
    L = pd.read_csv(R / "nmf_profile_labels.tsv", sep="\t").set_index("quantity")
    fig = plt.figure(figsize=(7.2, 5.1))
    gs = fig.add_gridspec(2, 3, hspace=0.55, wspace=0.42,
                          left=0.085, right=0.985, top=0.88, bottom=0.10)

    # A volcano, mid-chemo
    ax = clean(fig.add_subplot(gs[0, :2]), grid=True)
    q = M.mid_lmm_q.clip(lower=1e-300); y = -np.log10(q); x = M.mid_lmm_clr
    sig = M.mid_lmm_q < 0.05
    ax.scatter(x[~sig], y[~sig], s=7, color=GRAYMID, lw=0, alpha=0.8)
    ax.scatter(x[sig & (x > 0)], y[sig & (x > 0)], s=9, color=RED, lw=0, alpha=0.85)
    ax.scatter(x[sig & (x < 0)], y[sig & (x < 0)], s=9, color=BLUE, lw=0, alpha=0.85)
    ax.axvline(0, color=AXIS, lw=0.7)
    ax.axhline(-np.log10(0.05), color=MUTED, lw=0.7, ls=":")
    lab = pd.concat([M.nlargest(4, "mid_lmm_clr"), M.nsmallest(4, "mid_lmm_clr")])
    for r in lab.itertuples():
        ax.annotate(r.motif, (r.mid_lmm_clr, -np.log10(max(r.mid_lmm_q, 1e-300))),
                    fontsize=6.3, color=INK2, xytext=(0, 4), textcoords="offset points",
                    ha="center")
    ax.set_xlabel("Mid-chemotherapy effect on motif frequency (centred log-ratio)")
    ax.set_ylabel("$-\\log_{10}$ q")
    ax.text(0.985, 0.06, f"{int((sig & (x>0)).sum())} increased", transform=ax.transAxes,
            ha="right", fontsize=6.8, color=RED)
    ax.text(0.015, 0.06, f"{int((sig & (x<0)).sum())} decreased", transform=ax.transAxes,
            ha="left", fontsize=6.8, color=BLUE)
    panel_tag(ax, "A", dx=-0.075)

    # B effect by first base
    ax = clean(fig.add_subplot(gs[0, 2]))
    bases = list("ACGT"); pos = []
    data, cols = [], []
    for i, b in enumerate(bases):
        sub = M[M.base1 == b]
        data += [sub.mid_lmm_clr.values, sub.postrt_lmm_clr.values]
        pos += [i - 0.19, i + 0.19]; cols += [ORANGE, AQUA]
    box(ax, data, pos, cols, width=0.33, ptsize=2.2)
    ax.axhline(0, color=AXIS, lw=0.8)
    ax.set_xticks(range(4)); ax.set_xticklabels(bases)
    ax.set_xlabel("5' terminal base"); ax.set_ylabel("Effect (CLR)")
    ax.legend(handles=[Patch(facecolor=ORANGE, label="Mid-chemo"),
                       Patch(facecolor=AQUA, label="Post-RT")],
              loc="lower left", bbox_to_anchor=(-0.03, 1.0), ncol=2, handlelength=0.8,
              handleheight=0.8, columnspacing=0.7, handletextpad=0.4, fontsize=6.5)
    panel_tag(ax, "B", dy=1.22)

    # C replication mid vs post-RT
    ax = clean(fig.add_subplot(gs[1, 0]), grid=True)
    ax.scatter(M.mid_lmm_clr, M.postrt_lmm_clr, s=7, color=INK2, lw=0, alpha=0.45)
    lim = [min(M.mid_lmm_clr.min(), M.postrt_lmm_clr.min()) - 0.03,
           max(M.mid_lmm_clr.max(), M.postrt_lmm_clr.max()) + 0.03]
    ax.plot(lim, lim, color=MUTED, lw=0.8, ls="--")
    ax.axhline(0, color=AXIS, lw=0.6); ax.axvline(0, color=AXIS, lw=0.6)
    r = np.corrcoef(M.mid_lmm_clr, M.postrt_lmm_clr)[0, 1]
    nrep = int(M.replicated.isin(["up", "down"]).sum())
    ax.text(0.04, 0.94, f"r = {r:.2f}\n{nrep}/256 replicated", transform=ax.transAxes,
            va="top", fontsize=6.8, color=INK2)
    ax.set_xlim(lim); ax.set_ylim(lim)
    ax.set_xlabel("Mid-chemotherapy effect"); ax.set_ylabel("Post-radiotherapy effect")
    panel_tag(ax, "C")

    # D NMF profile effects forest: T-initiated group, its members, then the other profiles
    ax = clean(fig.add_subplot(gs[1, 1:]), grid="x")
    pos_ = ax.get_position(); ax.set_position([pos_.x0 + 0.12, pos_.y0, pos_.width - 0.12, pos_.height])
    T = T.copy()
    T["contrast"] = np.where(T.term.str.contains("mid-chemo"), "mid-chemo", "post-rt")
    members = L.loc["T_group", "members"].split("+")
    others = (T[(T.contrast == "mid-chemo") & ~T.quantity.isin(members + ["T_group"])]
              .sort_values("estimate", ascending=False).quantity.tolist())
    rows = ["T_group"] + members + others
    ypos = {q: len(rows) - 1 - i for i, q in enumerate(rows)}
    for _, r in T.iterrows():
        off = 0.16 if r.contrast == "mid-chemo" else -0.16
        c = ORANGE if r.contrast == "mid-chemo" else AQUA
        y = ypos[r.quantity] + off
        est, half = 100 * r.estimate, 100 * 1.96 * r.se
        ax.plot([est - half, est + half], [y, y], color=c, lw=1.6)
        ax.scatter([est], [y], s=16, color=c, zorder=3, lw=0.9, edgecolor="white")
    ax.axvline(0, color=AXIS, lw=0.8)
    ax.text(0, len(rows) - 0.40, "baseline", ha="center", va="bottom",
            fontsize=6.0, color=MUTED, clip_on=False)
    ax.set_yticks(list(ypos.values()))
    ticklab = [L.loc[q, "label"] for q in rows]
    ax.set_yticklabels(ticklab, fontsize=6.6)
    ax.set_xlabel("Change in contribution from baseline (percentage points)")
    ax.set_ylim(-0.55, len(rows) - 0.45)
    ax.legend(handles=[Line2D([], [], color=ORANGE, lw=1.6, marker="o", ms=3.4, label="Mid-chemo"),
                       Line2D([], [], color=AQUA, lw=1.6, marker="o", ms=3.4, label="Post-RT")],
              loc="lower left", ncol=1, handlelength=1.1, fontsize=6.6)
    panel_tag(ax, "D", dx=-0.40)

    fig.suptitle("Figure 2.  A reproducible genome-wide 5' end-motif programme on treatment",
                 x=0.085, ha="left", fontsize=9, fontweight="bold", y=0.965)
    fig.savefig(FIG / "fig_motif.png", bbox_inches="tight"); plt.close(fig); print("figure2 done")

figure2()

# ================================================================ FIGURE 3
def figure3():
    fig = plt.figure(figsize=(7.2, 5.3))
    gs = fig.add_gridspec(2, 3, hspace=0.58, wspace=0.45,
                          left=0.085, right=0.985, top=0.88, bottom=0.10)

    # A/B paired trajectories
    for i, (tp, sc) in enumerate([("post-rt", "chemo_score"), ("mid-chemo", "chemo_score")]):
        ax = clean(fig.add_subplot(gs[0, i]))
        j = PAIR[tp]
        for _, r in j.iterrows():
            up = r.delta > 0
            ax.plot([0, 1], [r[sc + "_b"], r[sc]], lw=0.7,
                    color=(RED if up else BLUE), alpha=0.45, zorder=2)
        ax.scatter(np.zeros(len(j)), j[sc + "_b"], s=7, color=BLUE, lw=0, zorder=3)
        ax.scatter(np.ones(len(j)), j[sc], s=7, color=TP_COL[tp], lw=0, zorder=3)
        ax.plot([0, 1], [j[sc + "_b"].median(), j[sc].median()], color=INK, lw=2, zorder=4)
        n, k = len(j), int((j.delta > 0).sum())
        lo, hi = wilson(k, n)
        ax.set_xticks([0, 1]); ax.set_xlim(-0.25, 1.25)
        ax.set_xticklabels(["Baseline", TP_SHORT[tp]], fontsize=6.8)
        ax.set_ylabel("Patient-held-out motif score")
        ax.set_title(f"{k}/{n} increased ({100*k/n:.0f}%, CI {100*lo:.0f}-{100*hi:.0f}%)",
                     fontsize=7.2, color=INK2, pad=4)
        panel_tag(ax, "AB"[i])

    # C ROC
    ax = clean(fig.add_subplot(gs[0, 2]), grid=True)
    for tp, sc in [("post-rt", "chemo_score"), ("mid-chemo", "chemo_score")]:
        pos = S[S.timepoint == tp][sc].values; neg = S[S.timepoint == "baseline"][sc].values
        f, t, a = roc(pos, neg)
        ax.plot(f, t, color=TP_COL[tp], lw=1.6,
                label=f"{TP_SHORT[tp]}  AUC {a:.3f}")
    ax.plot([0, 1], [0, 1], color=MUTED, lw=0.8, ls="--")
    ax.set_xlabel("False-positive rate"); ax.set_ylabel("True-positive rate")
    ax.set_xlim(0, 1); ax.set_ylim(0, 1.005)
    ax.legend(loc="lower right", fontsize=6.4, handlelength=1.2)
    panel_tag(ax, "C", dx=-0.30, dy=1.12)   # clear of the "1.0" tick label

    # D concordance forest across validations
    ax = clean(fig.add_subplot(gs[1, :]), grid="x")
    L = pd.read_csv(R / "length_controlled_motif_metrics.tsv", sep="\t")
    D = pd.read_csv(R / "dedup_crossfit_reproduction_metrics.tsv", sep="\t")
    P = pd.read_csv(R / "leave_one_panel_out_metrics.tsv", sep="\t")
    rows = []
    for tp in ["post-rt", "mid-chemo"]:
        j = PAIR[tp]; rows.append(("Primary, patient-held-out", tp, int((j.delta > 0).sum()), len(j)))
    for tp in ["post-rt", "mid-chemo"]:
        d = D[(D["mode"] == "deduplicated_retrained") & (D.contrast.str.startswith(tp)) & (D.score == "chemo_score")].iloc[0]
        rows.append(("Coordinate-deduplicated", tp, int(d.n_up), int(d.n_paired)))
    # Duplicate fraction (proxy for cfDNA input and amplification) as a fixed effect in every
    # per-motif model of the cross-fit; same folds, locked mid-chemotherapy vector (script 54).
    DC = pd.read_csv(R / "crossfit_dupcov_metrics.tsv", sep="\t")
    for tp in ["post-rt", "mid-chemo"]:
        d = DC[DC.contrast == tp].iloc[0]
        rows.append(("Duplicate fraction as covariate\nin weight learning", tp, int(d.n_up), int(d.n_paired)))
    for lb, nm in [("100_150", "Fragments 100-150 bp"), ("151_180", "Fragments 151-180 bp"),
                   ("181_220", "Fragments 181-220 bp")]:
        for tp in ["post-rt", "mid-chemo"]:
            d = L[(L.length_bin == lb) & (L.contrast == tp) & (L.score == "chemo_score")].iloc[0]
            rows.append((nm, tp, int(d.n_up), int(d.n_patients)))
    for src, tgt, nm in [("B", "C", "Trained in relapsed,\ntested in non-progressors"),
                         ("C", "B", "Trained in non-progressors,\ntested in relapsed")]:
        for tp in ["post-rt", "mid-chemo"]:
            d = P[(P.source_panel == src) & (P.target_panel == tgt) & (P.contrast == tp) & (P.score == "chemo_score")]
            if len(d): rows.append((nm, tp, int(d.iloc[0].n_up), int(d.iloc[0].n_paired)))
    names = list(dict.fromkeys([r[0] for r in rows]))
    ypos = {n: len(names) - 1 - i for i, n in enumerate(names)}
    for nm, tp, k, n in rows:
        off = 0.17 if tp == "post-rt" else -0.17
        c = ORANGE if tp == "mid-chemo" else AQUA
        y = ypos[nm] + off; p = k / n; lo, hi = wilson(k, n)
        ax.plot([lo, hi], [y, y], color=c, lw=1.5)
        ax.scatter([p], [y], s=15, color=c, zorder=3, lw=0.9, edgecolor="white")
        ax.text(1.012, y, f"{k}/{n}", fontsize=6.1, va="center", color=INK2)
    ax.axvline(0.5, color=MUTED, lw=0.7, ls=":")
    ax.set_yticks(list(ypos.values())); ax.set_yticklabels(list(ypos), fontsize=6.6)
    ax.set_xlim(0.45, 1.09); ax.set_xticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
    ax.set_xlabel("Patients whose score rose above their own baseline (95% CI)")
    ax.set_ylim(-0.6, len(names) - 0.4)
    ax.legend(handles=[Line2D([], [], color=AQUA, lw=1.5, marker="o", ms=3.4, label="Post-RT"),
                       Line2D([], [], color=ORANGE, lw=1.5, marker="o", ms=3.4, label="Mid-chemo")],
              loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2, fontsize=6.5, handlelength=1.1)
    panel_tag(ax, "D", dx=-0.25, dy=1.13)

    fig.suptitle("Figure 3.  A patient-held-out motif score separates on-treatment from post-operative baseline samples",
                 x=0.085, ha="left", fontsize=9, fontweight="bold", y=0.965)
    fig.savefig(FIG / "fig_score.png", bbox_inches="tight"); plt.close(fig); print("figure3 done")

figure3()

# ================================================================ FIGURE 5
def _larger_text(scale):
    """Run a figure function with its rc-default text sizes multiplied by `scale`."""
    keys = ["font.size", "axes.labelsize", "axes.titlesize", "xtick.labelsize", "ytick.labelsize", "legend.fontsize"]
    def deco(fn):
        def run(*args, **kwargs):
            with mpl.rc_context({k: mpl.rcParams[k] * scale for k in keys}):
                return fn(*args, **kwargs)
        return run
    return deco

@_larger_text(1.25)   # Figure 5 text was too small to read in print
def figure5():
    """Persistence through surveillance: per-patient trajectories over time since diagnosis
    and a per-timepoint summary. Off-therapy timepoints at 6, 12, 21 and 27 months were
    scheduled for high-risk patients only (Liu et al. 2021); risk group is not in the analysis
    dataset, so those samples are left out. 18 months was not a scheduled timepoint and is
    drawn hollow. Times are approximate (reviewed record). Panels C and D show the end-motif
    profile composition by phase (medians of the fixed-profile contributions), as a radar and as
    one line per profile."""
    CM = pd.read_csv(R / "clinical_sample_map.tsv", sep="\t")[["sample", "time_years_approx"]]
    D = S.merge(CM, on="sample", how="left")
    b = D[D.timepoint == "baseline"].set_index("patient")[["chemo_score", "time_years_approx"]]
    D = D.join(b, on="patient", rsuffix="_b", how="inner")
    D["delta"] = D.chemo_score - D.chemo_score_b
    ALL = ["post-rt", "mid-chemo", "end-tx", "3m off", "9m off", "15m off"]
    UNSCHED = ["18m off"]
    D = D[D.timepoint.isin(["baseline"] + ALL + UNSCHED)]
    order = [t for t in TP_ORDER if t in ALL + UNSCHED]
    tcol = {t: TP_COL.get(t, "#7d8187") for t in order}
    med_t = D.groupby("timepoint").time_years_approx.median()
    end_tx = med_t["end-tx"]

    fig = plt.figure(figsize=(7.2, 8.6))
    gs = fig.add_gridspec(3, 2, hspace=0.62, wspace=0.42, height_ratios=[1.25, 1.0, 1.5],
                          left=0.09, right=0.985, top=0.94, bottom=0.07)

    # A per-patient trajectories
    ax = clean(fig.add_subplot(gs[0, :]), grid="y")
    for pid, g in D[D.timepoint != "baseline"].groupby("patient"):
        g = g.dropna(subset=["time_years_approx"]).sort_values("time_years_approx")
        if not len(g):
            continue
        x = np.r_[g.time_years_approx_b.iloc[0], g.time_years_approx.values]
        y = np.r_[0.0, g.delta.values]
        ax.plot(x, y, color=GRAYMID, lw=0.6, alpha=0.55, zorder=1)
    for t in order:
        g = D[(D.timepoint == t) & D.time_years_approx.notna()]
        hollow = t in UNSCHED
        ax.scatter(g.time_years_approx, g.delta, s=9, zorder=2, lw=0.7,
                   color=("white" if hollow else tcol[t]), edgecolor=tcol[t], alpha=0.9)
    mx = [med_t[t] for t in ALL]; my = [D[D.timepoint == t].delta.median() for t in ALL]
    ax.plot([med_t["baseline"]] + mx, [0] + my, color=INK, lw=2.0, zorder=4, label="median, timepoints scheduled for all patients")
    ax.axhline(0, color=AXIS, lw=0.9)
    ax.axvline(end_tx, color=MUTED, lw=0.8, ls=":")
    ax.text(end_tx + 0.02, 1.02, "end of therapy (median)", transform=ax.get_xaxis_transform(),
            fontsize=7.8, color=MUTED, ha="left", va="bottom")
    ax.text(0.25, 1.02, "on therapy", transform=ax.get_xaxis_transform(),
            fontsize=8.0, color=INK2, ha="center", va="bottom")
    xmax = D.time_years_approx.max() + 0.1
    ax.text((end_tx + xmax) / 2, 1.02, "off-therapy surveillance", transform=ax.get_xaxis_transform(),
            fontsize=8.0, color=INK2, ha="center", va="bottom")
    ax.set_xlim(-0.05, xmax)
    ax.set_xlabel("Years from diagnosis (approximate)")
    ax.set_ylabel("Change in motif score\nfrom own baseline")
    ax.legend(loc="lower right", fontsize=7.8, handlelength=2.2)
    panel_tag(ax, "A", dx=-0.075, dy=1.12)

    # B per-timepoint summary
    ax = clean(fig.add_subplot(gs[1, :]), grid="y")
    lab = {"post-rt": "Post-\nRT", "mid-chemo": "Mid-\nchemo", "end-tx": "End of\ntherapy"}
    for i, t in enumerate(order):
        g = D[D.timepoint == t].delta
        k, n = int((g > 0).sum()), len(g)
        q1, q3 = g.quantile(0.25), g.quantile(0.75)
        ax.plot([i, i], [q1, q3], color=tcol[t], lw=1.6)
        hollow = t in UNSCHED
        ax.scatter([i], [g.median()], s=30, zorder=3, lw=1.1,
                   color=("white" if hollow else tcol[t]), edgecolor=tcol[t])
        ax.text(i, 1.02, f"{k}/{n}", transform=ax.get_xaxis_transform(), ha="center",
                fontsize=7.5, color=INK2)
    ax.axhline(0, color=AXIS, lw=0.9)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels([lab.get(t, t.replace("m off", " mo\noff")) for t in order], fontsize=7.8)
    ax.set_ylabel("Median change\n(IQR)"); ax.set_ylim(-0.1, 2.6)
    ax.text(0.0, 1.16, "patients above own baseline", transform=ax.transAxes, fontsize=7.5,
            color=MUTED)
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=INK2, ms=4.5, label="scheduled for all patients"),
                       Line2D([], [], marker="o", ls="", mfc="white", mec=INK2, ms=4.5,
                              label="not scheduled")],
              loc="lower right", fontsize=7.5, handletextpad=0.3)
    panel_tag(ax, "B", dx=-0.075, dy=1.2)

    # C, D end-motif profile composition by phase: radar (profiles on the circumference, one
    # polygon per phase) and the same medians as one line per profile. Medians of the
    # fixed-profile contributions (nmf_projected_contributions.tsv) over all medulloblastoma
    # libraries at each phase; off therapy pools the 3-, 9- and 15-month timepoints, as in A and B.
    PRJ = pd.read_csv(R / "nmf_projected_contributions.tsv", sep="\t")
    LBL = pd.read_csv(R / "nmf_profile_labels.tsv", sep="\t").set_index("quantity")
    PRJ = PRJ[PRJ.subtype.isin(["SHH", "G3", "G4", "WNT"]) & PRJ["sample"].isin(S["sample"])].copy()  # 468-library analysis set
    PRJ["phase"] = PRJ.timepoint.where(~PRJ.timepoint.isin(["3m off", "9m off", "15m off"]), "off therapy")
    PH = ["baseline", "post-rt", "mid-chemo", "end-tx", "off therapy"]
    PRJ = PRJ[PRJ.phase.isin(PH)]
    AXP = ["P3", "P4", "P2", "P1", "P5"]                    # T-initiated pair adjacent, then background, CC-rich, A-rich
    medP = PRJ.groupby("phase")[AXP].median().loc[PH] * 100
    nP = PRJ.phase.value_counts()
    PCOL = {"baseline": BLUE, "post-rt": AQUA, "mid-chemo": ORANGE, "end-tx": "#8a8d91", "off therapy": "#7b57c2"}
    PLAB = {"baseline": "Baseline", "post-rt": "Post-RT", "mid-chemo": "Mid-chemo", "end-tx": "End of therapy",
            "off therapy": "Off therapy (3\u201315 mo)"}
    short = {q: LBL.loc[q, "label"].split(" (")[0] + "\n" + LBL.loc[q, "label"].split(" (")[1].rstrip(")") for q in AXP}

    ax = fig.add_subplot(gs[2, 0], polar=True)
    k = len(AXP); ang = np.linspace(0, 2 * np.pi, k, endpoint=False); aa = np.r_[ang, ang[0]]
    RMAX, RINGS = 40, [10, 20, 30, 40]
    ax.set_theta_offset(np.pi / 2); ax.set_theta_direction(-1)
    ax.set_ylim(0, RMAX); ax.set_yticks([]); ax.set_xticks([])
    ax.grid(False); ax.spines["polar"].set_visible(False); ax.set_facecolor("white")
    for r_ in RINGS:
        ax.plot(aa, [r_] * (k + 1), color=GRID, lw=0.8, zorder=1)
    for a in ang:
        ax.plot([a, a], [0, RMAX], color=GRID, lw=0.8, zorder=1)
    for r_ in RINGS:                                        # ring values along the top spoke
        ax.text(ang[0] + 0.10, r_, f"{r_}%", fontsize=7.0, color=MUTED, ha="left", va="center")
    for a, q in zip(ang, AXP):
        ax.text(a, RMAX * 1.22, short[q], fontsize=7.8, color=INK2, ha="center", va="center", linespacing=1.15)
    for ph in PH:
        v = medP.loc[ph].values; vv = np.r_[v, v[0]]
        ax.fill(aa, vv, color=PCOL[ph], alpha=0.12 if ph != "baseline" else 0.28, lw=0, zorder=2)
        ax.plot(aa, vv, color=PCOL[ph], lw=0.35, zorder=3, solid_capstyle="round", solid_joinstyle="round")
        ax.scatter(ang, v, s=7, color=PCOL[ph], zorder=4, lw=0)
    ax.legend(handles=[Patch(facecolor=PCOL[ph], alpha=0.7, edgecolor=PCOL[ph], lw=0.5,
                             label=f"{PLAB[ph]} (n = {nP[ph]})") for ph in PH],
              loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=2, fontsize=7.4, handlelength=1.1,
              handleheight=0.85, columnspacing=0.9, labelspacing=0.3)
    panel_tag(ax, "C", dx=-0.22, dy=1.22)

    ax = clean(fig.add_subplot(gs[2, 1]), grid="y")
    PRC = PROF_COL
    xp = np.arange(len(PH))
    ax.axvspan(0.5, 2.5, color="#f3f2ee", zorder=0, lw=0)
    ax.text(1.5, 39, "on treatment", ha="center", va="top", fontsize=7.5, color=MUTED)
    for q in AXP:
        ax.plot(xp, medP[q].values, color=PRC[q], lw=1.2, marker="o", ms=3, mew=0, zorder=3)
    ends = sorted([(medP[q].values[-1], q) for q in AXP]); ys = [e_[0] for e_ in ends]
    for i in range(1, len(ys)):
        if ys[i] - ys[i - 1] < 1.6: ys[i] = ys[i - 1] + 1.6
    for (v, q), yv in zip(ends, ys):
        ax.text(xp[-1] + 0.14, yv, q, fontsize=7.8, color=PRC[q], va="center")
    ax.set_xticks(xp); ax.set_xticklabels(["Base-\nline", "Post-\nRT", "Mid-\nchemo", "End of\ntherapy", "Off\ntherapy"], fontsize=7.8)
    ax.set_xlim(-0.3, len(PH) - 0.4); ax.set_ylim(0, 40)
    ax.set_ylabel("Median profile contribution (%)", fontsize=8.8)
    panel_tag(ax, "D", dx=-0.2, dy=1.22)

    fig.suptitle("Figure 5.  The shift persists through surveillance",
                 x=0.09, ha="left", fontsize=9, fontweight="bold", y=0.99)
    fig.savefig(FIG / "fig_longitudinal.png", bbox_inches="tight"); plt.close(fig)
    print("figure5 done: median end-tx time %.2f y" % end_tx)

figure5()


# ================================================================ FIGURE 4
def figure4():
    DIL = pd.read_csv(R / "host_origin_dilution_test.tsv", sep="\t").set_index("contrast")
    CN = pd.read_csv(R / "cn_dosage_slope_per_patient.tsv", sep="\t")
    CNS = pd.read_csv(R / "cn_dosage_slope_cohort_summary.tsv", sep="\t").set_index("phase")
    OBS = pd.read_csv(R / "host_origin_regional_observed.tsv", sep="\t").set_index("phase")
    LOW = pd.read_csv(R / "host_origin_lowfrac_stratum.tsv", sep="\t").iloc[0]
    SZ = pd.read_csv(R / "size_decov_locked_ratios.tsv", sep="\t").merge(
        S[["sample", "timepoint"]], on="sample")
    SZ = SZ[SZ.qc_pass.astype(str).str.upper().isin(["TRUE", "1"])]

    fig = plt.figure(figsize=(7.2, 5.4))
    gs = fig.add_gridspec(2, 3, hspace=0.6, wspace=0.45,
                          left=0.085, right=0.985, top=0.88, bottom=0.10)

    # A/B dilution regression
    for i, tp in enumerate(["post-rt", "mid-chemo"]):
        ax = clean(fig.add_subplot(gs[0, i]), grid=True)
        j = PAIR[tp]; d = DIL.loc[tp]
        x = j.FRAC_b.values; y = j.delta.values
        ax.scatter(x, y, s=11, color=TP_COL[tp], lw=0, alpha=0.75)
        xs = np.linspace(0, max(x) * 1.02, 100)
        # 95% confidence band for the fitted mean: b0 + b1*x +/- t * s * sqrt(1/n + (x-xbar)^2/Sxx).
        # Adding the marginal CI limits of the intercept and slope does not give a valid band.
        b1, b0 = np.polyfit(x, y, 1)
        n = len(x); xbar = x.mean(); sxx = ((x - xbar) ** 2).sum()
        resid = y - (b0 + b1 * x)
        s = np.sqrt((resid ** 2).sum() / (n - 2))
        tcrit = stats.t.ppf(0.975, n - 2)
        se_fit = s * np.sqrt(1.0 / n + (xs - xbar) ** 2 / sxx)
        ax.plot(xs, b0 + b1 * xs, color=INK, lw=1.4)
        ax.fill_between(xs, b0 + b1 * xs - tcrit * se_fit, b0 + b1 * xs + tcrit * se_fit,
                        color=INK, alpha=0.08, lw=0)
        se_b1 = s / np.sqrt(sxx)
        slope_lo, slope_hi = b1 - tcrit * se_b1, b1 + tcrit * se_b1
        ax.axhline(0, color=AXIS, lw=0.8)
        ax.set_xlabel("Baseline tumour fraction"); ax.set_ylabel("Change in motif score")
        ax.set_title(TP_LAB[tp], fontsize=7.4, color=INK2, pad=3)
        ax.text(0.97, 0.05,
                f"intercept {b0:.2f}\nslope {b1:.2f} ({slope_lo:.2f} to {slope_hi:.2f})\n95% band for fitted mean",
                transform=ax.transAxes, ha="right", va="bottom", fontsize=6.3, color=INK2)
        panel_tag(ax, "AB"[i])

    # C tumour-fraction tertiles + low-signal stratum
    ax = clean(fig.add_subplot(gs[0, 2]))
    cats, cols, labs = [], [], []
    for tp in ["post-rt", "mid-chemo"]:
        j = PAIR[tp].copy()
        j["t"] = pd.qcut(j.FRAC_b, 3, labels=["low", "mid", "high"])
        for t in ["low", "mid", "high"]:
            cats.append(j[j.t == t].delta.values); cols.append(TP_COL[tp])
    box(ax, cats, [0, 1, 2, 3.4, 4.4, 5.4], cols, width=0.62, ptsize=2.6)
    ax.axhline(0, color=AXIS, lw=0.8)
    ax.set_xticks([0, 1, 2, 3.4, 4.4, 5.4])
    ax.set_xticklabels(["T1", "T2", "T3", "T1", "T2", "T3"], fontsize=6.6)
    ax.set_ylabel("Change in motif score")
    for xr, c, lb in [((0, 2), AQUA, "Post-RT"), ((3.4, 5.4), ORANGE, "Mid-chemo")]:
        ax.annotate("", xy=(xr[0] - 0.3, -0.115), xytext=(xr[1] + 0.3, -0.115),
                    xycoords=("data", "axes fraction"), textcoords=("data", "axes fraction"),
                    arrowprops=dict(arrowstyle="-", color=c, lw=1.5), annotation_clip=False)
        ax.text(np.mean(xr), -0.155, lb, transform=ax.get_xaxis_transform(), ha="center",
                va="top", fontsize=6.4, color=c)
    ax.set_xlabel("Baseline tumour-fraction tertile", labelpad=24)
    panel_tag(ax, "C")

    # D copy-number dosage slopes
    ax = clean(fig.add_subplot(gs[1, 0]))
    rng = np.random.default_rng(1)
    lim = float(np.nanmax(np.abs(CN.beta_std.values))) * 1.15   # axis from the data: no point is clipped
    for i, ph in enumerate(["postrt", "chemo"]):
        v = CN[(CN.phase == ph) & CN.beta_std.notna()].beta_std.values
        null_sd = CNS.loc[ph].splithalf_null_sd
        ax.add_patch(plt.Rectangle((i - 0.34, -null_sd), 0.68, 2 * null_sd,
                                   color=GRAYMID, alpha=0.35, lw=0, zorder=1))
        ax.scatter(i + rng.uniform(-0.17, 0.17, len(v)), v, s=13,
                   color=(ORANGE if ph == "chemo" else AQUA), lw=0, alpha=0.8, zorder=3)
        ax.plot([i - 0.28, i + 0.28], [np.median(v)] * 2, color=INK, lw=1.6, zorder=4)
        ax.text(i, lim * 0.68, f"{int((v>0).sum())}/{len(v)} positive\np = {CNS.loc[ph].p_sign:.2f}",
                ha="center", fontsize=6.2, color=INK2)
    ax.axhline(0, color=AXIS, lw=0.8)
    ax.set_xticks([0, 1]); ax.set_xticklabels(["Post-RT", "Mid-chemo"], fontsize=6.8)
    ax.set_xlim(-0.55, 1.55); ax.set_ylim(-lim, lim)
    ax.set_ylabel("Copy-number dosage slope\n(standardised, per patient)")
    ax.text(0.02, 0.03, "shaded: baseline split-half\nno-treatment null (±1 SD)",
            transform=ax.transAxes, fontsize=5.9, color=MUTED)
    panel_tag(ax, "D")

    # E observed change in copy-depleted vs copy-gained territory
    ax = clean(fig.add_subplot(gs[1, 1]))
    w = 0.33
    for i, ph in enumerate(["postrt", "chemo"]):
        r = OBS.loc[ph]
        for k, (col, val, nup, nev) in enumerate([
                (BLUE, r.median_d_low, r.n_up_low, r.n_eval_low),
                (RED, r.median_d_high, r.n_up_high, r.n_eval_high)]):
            ax.bar(i + (k - 0.5) * w, val, width=w * 0.92, color=col, lw=0.9, edgecolor="white")
            ax.text(i + (k - 0.5) * w, val + 0.06, f"{int(nup)}/{int(nev)}", ha="center",
                    fontsize=6.0, color=INK2)
        ax.text(i, -0.28, f"p = {r.wilcoxon_high_vs_low_p:.2f}", ha="center", fontsize=6.2,
                color=INK2)
    ax.axhline(0, color=AXIS, lw=0.8)
    ax.set_xticks([0, 1]); ax.set_xticklabels(["Post-RT", "Mid-chemo"], fontsize=6.8)
    ax.set_ylabel("Median regional change from baseline")
    ax.set_ylim(-0.4, 2.9)
    ax.legend(handles=[Patch(facecolor=BLUE, label="Copy-depleted bins"),
                       Patch(facecolor=RED, label="Copy-gained bins")],
              loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncol=1, fontsize=6.2,
              handlelength=0.8, handleheight=0.8, handletextpad=0.4, labelspacing=0.2)
    panel_tag(ax, "E", dy=1.3)

    # F size deconvolution ratios
    ax = clean(fig.add_subplot(gs[1, 2]))
    keys = ["baseline", "post-rt", "mid-chemo"]
    pos, data, cols = [], [], []
    for i, k in enumerate(keys):
        data.append(SZ[SZ.timepoint == k].amp_ratio.values); pos.append(i); cols.append(TP_COL[k])
    box(ax, data, pos, cols, width=0.6, ptsize=2.4)
    ax.set_xticks(range(3)); ax.set_xticklabels(["Baseline", "Post-\nRT", "Mid-\nchemo"], fontsize=6.6)
    ax.set_ylabel("Intra/inter-nucleosomal\namplitude ratio"); ax.set_ylim(0, max(np.concatenate(data)) * 1.05)
    lm = pd.read_csv(R / "size_decov_locked_lmm.tsv", sep="\t")
    a1 = lm[(lm.metric == "amp_ratio") & lm.term.str.contains("mid-chemo")].iloc[0]
    a2 = lm[(lm.metric == "amp_ratio") & lm.term.str.contains("post-rt")].iloc[0]
    ax.text(0.5, 0.97, f"+{a1.estimate:.2f}, q = {a1.q:.0e}\n+{a2.estimate:.2f}, q = {a2.q:.0e}",
            transform=ax.transAxes, ha="center", va="top", fontsize=6.2, color=INK2)
    panel_tag(ax, "F")

    fig.suptitle("Figure S1.  The paired change is unrelated to estimated tumour fraction",
                 x=0.085, ha="left", fontsize=9, fontweight="bold", y=0.965)
    fig.savefig(FIG / "fig_origin.png", bbox_inches="tight"); plt.close(fig)
    print("figure4 done; low-signal stratum:", int(LOW.n_patients_up), "/", int(LOW.n_patients))

figure4()

# ================================================================ FIGURE 5
SETLAB = {"cpg_islands": "CpG islands", "tss_protein_coding": "TSS, protein-coding",
          "ccre_promoter_like": "Promoter-like cCRE", "ccre_proximal_enhancer": "Proximal enhancer",
          "ccre_distal_enhancer": "Distal enhancer", "ccre_dnase_h3k4me3": "DNase-H3K4me3 cCRE",
          "ccre_ctcf_only": "CTCF-only cCRE", "repeat_alu": "Alu repeats", "repeat_l1": "L1 repeats"}


# ================================================================ FIGURE 6
def figure6():
    OM = pd.read_csv(R / "host_origin_outcome_magnitude.tsv", sep="\t").set_index("contrast")
    P = pd.read_csv(R / "leave_one_panel_out_metrics.tsv", sep="\t")
    fig = plt.figure(figsize=(7.2, 2.9))
    gs = fig.add_gridspec(1, 3, wspace=0.45, left=0.085, right=0.985, top=0.80, bottom=0.26)

    # A magnitude by eventual outcome
    ax = clean(fig.add_subplot(gs[0, 0]))
    data, pos, cols = [], [], []
    for i, tp in enumerate(["mid-chemo", "post-rt"]):
        j = PAIR[tp]
        data += [j[j.panel == "C"].delta.values, j[j.panel == "B"].delta.values]
        pos += [i * 3.0, i * 3.0 + 1.05]; cols += [BLUE, RED]
    box(ax, data, pos, cols, width=0.72, ptsize=3.2)
    ax.axhline(0, color=AXIS, lw=0.8)
    top = max(np.max(d) for d in data)
    ax.set_ylim(top=top + 1.0)
    ax.set_xticks(pos)
    ax.set_xticklabels(["No\nprogression", "Relapsed", "No\nprogression", "Relapsed"],
                       fontsize=5.9)
    for i, tp in enumerate(["mid-chemo", "post-rt"]):
        r = OM.loc[tp]
        yb = top + 0.35
        ax.plot([i * 3.0, i * 3.0, i * 3.0 + 1.05, i * 3.0 + 1.05], [yb - 0.12, yb, yb, yb - 0.12],
                color=INK2, lw=0.7)
        ax.text(i * 3.0 + 0.52, yb + 0.08, f"p = {r.adjusted_p:.3f}",
                ha="center", va="bottom", fontsize=6.3, color=INK2)
        ax.text(i * 3.0 + 0.52, -0.20, TP_SHORT[tp], transform=ax.get_xaxis_transform(),
                ha="center", va="top", fontsize=6.6, color=INK2)
    ax.set_ylabel("Change in motif score")
    panel_tag(ax, "A", dx=-0.24, dy=1.10)

    # B ROC for eventual relapse
    ax = clean(fig.add_subplot(gs[0, 1]), grid=True)
    for tp in ["mid-chemo", "post-rt"]:
        j = PAIR[tp]
        pos_ = -j[j.panel == "B"].delta.values   # blunted response predicts relapse
        neg_ = -j[j.panel == "C"].delta.values
        f, t, a = roc(pos_, neg_)
        r = OM.loc[tp]
        ax.plot(f, t, color=TP_COL[tp], lw=1.6,
                label=f"{TP_SHORT[tp]}  AUC {a:.2f} ({r.auc_lo:.2f}-{r.auc_hi:.2f})")
    ax.plot([0, 1], [0, 1], color=MUTED, lw=0.8, ls="--")
    ax.set_xlabel("False-positive rate", fontsize=7.0); ax.set_ylabel("True-positive rate", fontsize=7.0)
    ax.set_xlim(0, 1); ax.set_ylim(0, 1.005)
    ax.legend(loc="lower right", fontsize=6.0, handlelength=1.2)
    panel_tag(ax, "B", dx=-0.22, dy=1.10)

    # C adjusted effect + transfer
    ax = clean(fig.add_subplot(gs[0, 2]), grid="x")
    labels, ests, los, his, cols = [], [], [], [], []
    for tp in ["mid-chemo", "post-rt"]:
        r = OM.loc[tp]
        labels.append(f"{TP_SHORT[tp]}")
        ests.append(r.adjusted_effect); los.append(r.adjusted_lo); his.append(r.adjusted_hi)
        cols.append(TP_COL[tp])
    y = np.arange(len(labels))[::-1]
    for yi, e, lo, hi, c in zip(y, ests, los, his, cols):
        ax.plot([lo, hi], [yi, yi], color=c, lw=1.8)
        ax.scatter([e], [yi], s=20, color=c, zorder=3, lw=0.9, edgecolor="white")
    ax.axvline(0, color=AXIS, lw=0.8)
    ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=6.8)
    ax.set_ylim(-0.8, len(labels) - 0.2)
    ax.set_xlabel("Adjusted difference in score change,\nrelapsed minus no progression (95% CI)", fontsize=7.0)
    for tp, c, yy in [("mid-chemo", ORANGE, 0.93), ("post-rt", AQUA, 0.86)]:
        r = OM.loc[tp]
        ax.text(0.03, yy, f"{TP_SHORT[tp]}: {r.median_delta_relapsed:.2f} vs "
                f"{r.median_delta_no_progression:.2f} (n = {int(r.n_relapsed)} vs "
                f"{int(r.n_no_progression)})", transform=ax.transAxes, fontsize=6.0, color=c)
    L = P[P.score == "chemo_score"].set_index(["source_panel", "contrast"]).auc
    tr = (f"relapsed to no progression, {L['B', 'mid-chemo']:.2f} mid-chemo and {L['B', 'post-rt']:.2f} post-RT; "
          f"the reverse, {L['C', 'mid-chemo']:.2f} and {L['C', 'post-rt']:.2f}")
    panel_tag(ax, "C", dx=-0.22, dy=1.10)

    fig.text(0.085, 0.015, "Weights learned in one outcome group, applied to the other (AUC): " + tr, fontsize=5.9, color=INK2, ha="left")
    fig.suptitle("Figure S6.  Score change by eventual outcome",
                 x=0.085, ha="left", fontsize=9, fontweight="bold", y=0.985)
    fig.savefig(FIG / "fig_outcome.png", bbox_inches="tight"); plt.close(fig); print("figure6 done")

figure6()

# ================================================================ FIGURE 4 (modality)
def figure_modality():
    """Fig. 4: the two on-treatment windows. Every statistic is read from the tables written by
    scripts/02_validation/62_window_comparison.py; nothing is computed here."""
    W = pd.read_csv(R / "window_motif_effects.tsv", sep="\t")
    ST = pd.read_csv(R / "window_comparison_stats.tsv", sep="\t").set_index("statistic")["value"]
    AU = pd.read_csv(R / "window_cross_auc.tsv", sep="\t")
    ep, em, med, q = W.postrt_vs_base.values, W.midchemo_vs_base.values, W.midchemo_minus_postrt.values, W.q.values
    cg = W.cpg.values.astype(bool)
    nsig, nboth = int(ST["n_motifs_differ_q05"]), int(ST["n_patients_both_windows"])
    r, cos, slope = ST["pearson_r"], ST["cosine"], ST["slope"]

    fig = plt.figure(figsize=(7.2, 4.7))
    gs = fig.add_gridspec(2, 2, hspace=0.62, wspace=0.34,
                          left=0.095, right=0.985, top=0.87, bottom=0.11)

    # A effect vectors agree
    ax = clean(fig.add_subplot(gs[0, 0]), grid=True)
    ax.scatter(ep, em, s=8, color=INK2, lw=0, alpha=0.5)
    lim = [min(em.min(), ep.min()) - 0.05, max(em.max(), ep.max()) + 0.05]
    ax.plot(lim, lim, color=MUTED, lw=0.8, ls="--")
    ax.axhline(0, color=AXIS, lw=0.6); ax.axvline(0, color=AXIS, lw=0.6)
    ax.set_xlim(lim); ax.set_ylim(lim)
    ax.text(0.04, 0.95, f"r = {r:.2f}\ncosine = {cos:.2f}\nslope = {slope:.2f}",
            transform=ax.transAxes, va="top", fontsize=6.6, color=INK2)
    ax.set_xlabel("Change vs baseline, post-RT (before chemotherapy)", fontsize=7.0)
    ax.set_ylabel("Change vs baseline,\nmid-chemotherapy", fontsize=7.0)
    panel_tag(ax, "A", dx=-0.19)

    # B direct paired difference between windows
    ax = clean(fig.add_subplot(gs[0, 1]), grid=True)
    y = -np.log10(np.clip(q, 1e-12, None))
    ax.scatter(med[~cg], y[~cg], s=8, color=GRAYMID, lw=0, alpha=0.9, label="no CpG")
    ax.scatter(med[cg], y[cg], s=11, color=BLUE, lw=0, alpha=0.9, label="contains CG")
    ax.axhline(-np.log10(0.05), color=MUTED, lw=0.7, ls=":")
    ax.axvline(0, color=AXIS, lw=0.7)
    ax.set_xlim(-0.22, 0.22)
    ax.set_xlabel("Paired difference between windows\n(mid-chemotherapy minus post-RT)", fontsize=7.0)
    ax.set_ylabel("$-\\log_{10}$ q", fontsize=7.0)
    ax.text(0.03, 0.95, f"{nsig}/256 motifs differ\n(n = {nboth} patients)",
            transform=ax.transAxes, va="top", fontsize=6.6, color=INK2)
    ax.legend(loc="upper right", fontsize=6.2, handlelength=0.9, markerscale=1.3)
    panel_tag(ax, "B", dx=-0.19)

    # C magnitude comparison
    ax = clean(fig.add_subplot(gs[1, 0]))
    box(ax, [np.abs(ep), np.abs(em), np.abs(med)], [0, 1, 2],
        [AQUA, ORANGE, GRAYMID], width=0.6, ptsize=2.2)
    ax.set_xticks([0, 1, 2])
    ax.set_xticklabels(["Post-RT vs\nbaseline", "Mid-chemo vs\nbaseline", "Mid-chemo vs\npost-RT"], fontsize=6.4)
    ax.set_ylabel("|median change| per motif (CLR)", fontsize=7.0)
    ax.text(0.97, 0.95, f"largest: {np.abs(ep).max():.2f} / {np.abs(em).max():.2f} / {np.abs(med).max():.2f}",
            transform=ax.transAxes, ha="right", va="top", fontsize=6.3, color=INK2)
    panel_tag(ax, "C", dx=-0.19)

    # D cross-applied scores
    ax = clean(fig.add_subplot(gs[1, 1]))
    def auc_of(tp, wv):
        return float(AU[(AU.window == tp) & (AU.weights == wv)].auc.iloc[0])
    vals = [[auc_of("post-rt", "mid-chemo"), auc_of("post-rt", "post-rt")],
            [auc_of("mid-chemo", "mid-chemo"), auc_of("mid-chemo", "post-rt")]]
    w = 0.33
    for i, row in enumerate(vals):
        for k, v in enumerate(row):
            c = ORANGE if k == 0 else AQUA
            ax.bar(i + (k - 0.5) * w, v, width=w * 0.9, color=c, lw=0.9, edgecolor="white")
            ax.text(i + (k - 0.5) * w, v + 0.012, f"{v:.3f}", ha="center", fontsize=6.2, color=INK2)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["Post-RT samples", "Mid-chemo samples"], fontsize=6.6)
    ax.set_ylim(0.5, 1.0); ax.set_ylabel("Held-out AUC vs baseline", fontsize=7.0)
    ax.legend(handles=[Patch(facecolor=ORANGE, label="Scored with mid-chemotherapy weights"),
                       Patch(facecolor=AQUA, label="Scored with post-RT weights")],
              loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncol=1, fontsize=6.2,
              handlelength=0.8, handleheight=0.8, handletextpad=0.4, labelspacing=0.2)
    panel_tag(ax, "D", dx=-0.19, dy=1.30)

    fig.suptitle("Figure 4.  The two treatment windows carry strongly concordant signatures",
                 x=0.085, ha="left", fontsize=9, fontweight="bold", y=0.975)
    fig.savefig(FIG / "fig_modality.png", bbox_inches="tight"); plt.close(fig)
    print(f"figure modality done: {nsig}/256 differ; n={nboth}; r {r:.3f}")

figure_modality()


# ================================================================ FIGURE S2
def figure_s2():
    """Low-tumour pairs and other embryonal tumours."""
    LOW = pd.read_csv(R / "host_origin_lowfrac_stratum.tsv", sep="\t")
    NM = pd.read_csv(R / "nonmb_locked_scores.tsv", sep="\t")
    NP = pd.read_csv(R / "nonmb_locked_paired.tsv", sep="\t").set_index("set")

    fig = plt.figure(figsize=(7.2, 2.9))
    gs = fig.add_gridspec(1, 2, wspace=0.55, width_ratios=[2.0, 1.0],
                          left=0.27, right=0.985, top=0.80, bottom=0.18)

    # A low-tumour strata
    ax = clean(fig.add_subplot(gs[0, 0]), grid="x")
    pick = [(LOW.stratum.str.startswith("Follow-up MRD-negative"), "Follow-up MRD-negative, TF < 2%\n(baseline unconstrained)"),
            (LOW.stratum == "Baseline and follow-up both tumour fraction < 5%, all post-baseline timepoints", "Both samples TF < 5%"),
            (LOW.stratum == "Baseline and follow-up both MRD-negative, all post-baseline timepoints", "Both samples MRD-negative"),
            (LOW.stratum.str.startswith("Baseline and follow-up both MRD-negative and"), "Both MRD-negative and TF < 5%")]
    for i, (m, lab) in enumerate(pick):
        r = LOW[m].iloc[0]; k, n = int(r.n_patients_up), int(r.n_patients)
        lo, hi = wilson(k, n)
        c = GRAYMID if i == 0 else INK
        ax.plot([lo, hi], [i, i], color=c, lw=1.6)
        ax.scatter([k / n], [i], s=18, color=c, zorder=3, lw=0.9, edgecolor="white")
        ax.text(1.012, i, f"{k}/{n}   baseline TF {100*r.median_baseline_frac:.0f}%",
                fontsize=6.1, va="center", color=INK2)
    ax.set_yticks(range(len(pick))); ax.set_yticklabels([p[1] for p in pick], fontsize=6.4)
    ax.invert_yaxis(); ax.axvline(0.5, color=MUTED, lw=0.7, ls=":")
    ax.set_xlim(0.45, 1.32); ax.set_xticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
    ax.set_xlabel("Patients whose median score change is positive (95% CI)")
    panel_tag(ax, "A", dx=-0.62, dy=1.12)

    # B other CNS embryonal tumours, same trial, locked weights
    ax = clean(fig.add_subplot(gs[0, 1]))
    nb = NM[NM.timepoint == "baseline"].set_index("patient")
    for i, tp in enumerate(["post-rt", "mid-chemo"]):
        t = NM[NM.timepoint == tp].set_index("patient").join(nb, rsuffix="_b", how="inner")
        x0 = i * 2.2
        for _, r in t.iterrows():
            ax.plot([x0, x0 + 1], [r.chemo_score_b, r.chemo_score], lw=0.8,
                    color=(RED if r.chemo_score > r.chemo_score_b else BLUE), alpha=0.6)
        ax.scatter(np.full(len(t), x0), t.chemo_score_b, s=8, color=BLUE, lw=0, zorder=3)
        ax.scatter(np.full(len(t), x0 + 1), t.chemo_score, s=8, color=TP_COL[tp], lw=0, zorder=3)
        r = NP.loc[tp]
        ax.text(x0 + 0.5, 1.02, f"{int(r.n_patients_up)}/{int(r.n_patients)}",
                transform=ax.get_xaxis_transform(), ha="center", fontsize=6.4, color=INK2)
    ax.set_xticks([0, 1, 2.2, 3.2])
    ax.set_xticklabels(["Base", "Post-\nRT", "Base", "Mid-\nchemo"], fontsize=6.2)
    ax.set_ylabel("Locked motif score")
    ax.set_title("Pineoblastoma, ATRT, ETMR", fontsize=6.8, color=INK2, pad=12)
    panel_tag(ax, "B", dx=-0.42, dy=1.12)

    fig.suptitle("Figure S5.  Low-tumour pairs and other embryonal tumours",
                 x=0.03, ha="left", fontsize=9, fontweight="bold", y=0.985)
    fig.savefig(FIG / "fig_s2_alternatives.png", bbox_inches="tight"); plt.close(fig)
    print("figure S2 done")

figure_s2()


# ================================================================ FIGURE S4 (NMF profiles)
def figure_s4_profiles():
    from matplotlib.textpath import TextPath
    from matplotlib.patches import PathPatch
    from matplotlib.font_manager import FontProperties
    import matplotlib.transforms as mtrans
    W = pd.read_csv(R / "nmf_profiles.tsv", sep="\t").set_index("motif")
    L = pd.read_csv(R / "nmf_profile_labels.tsv", sep="\t").set_index("quantity")
    P = pd.read_csv(R / "nmf_projected_contributions.tsv", sep="\t")
    E = pd.read_csv(R / "nmf_patient_lmm_effects.tsv", sep="\t")
    E = E[(E.model == "primary") & (E.term == "timepointmid-chemo")].set_index("quantity").estimate
    members = L.loc["T_group", "members"].split("+")
    others = [p for p in W.columns if p not in members]
    flat = [p for p in others if abs(E[p]) < 0.02]
    risers = sorted([p for p in others if p not in flat], key=lambda p: E[p])
    order = members + flat + risers                              # stacking order, bottom -> top
    col = PROF_COL

    TPS = ["baseline", "post-rt", "mid-chemo", "end-tx", "3m off", "6m off", "9m off", "12m off",
           "15m off", "18m off", "21m off", "27m off", "off therapy"]
    LAB = {"baseline": "Baseline", "post-rt": "Post-RT", "mid-chemo": "Mid-chemo",
           "end-tx": "End of therapy", "off therapy": "Off therapy"}
    P = P[P.timepoint.isin(TPS)].copy()
    P["block"] = np.where(P.subtype.isin(["SHH", "G3", "G4", "WNT"]), "Medulloblastoma", "Other embryonal tumours")
    P = P[(P.block != "Medulloblastoma") | P["sample"].isin(S["sample"])]   # 468-library analysis set
    # other embryonal tumours have 1-4 surveillance libraries per timepoint, so theirs are pooled
    P.loc[(P.block != "Medulloblastoma") & P.timepoint.str.endswith("off"), "timepoint"] = "off therapy"

    fig = plt.figure(figsize=(7.2, 10.6))
    gsA = fig.add_gridspec(1, 1, left=0.08, right=0.80, top=0.95, bottom=0.735)
    gsP = fig.add_gridspec(len(order), 1, hspace=0.62, left=0.08, right=0.985, top=0.575, bottom=0.04)

    # A contributions per library, grouped by timepoint, sorted by T-initiated share
    ax = fig.add_subplot(gsA[0]); ax.spines[["top", "right"]].set_visible(False)
    x = 0; gap_tp, gap_block = 1.2, 6; ticks = []; blocks = []
    for blk in ["Medulloblastoma", "Other embryonal tumours"]:
        b0 = x
        for tp in TPS:
            d = P[(P.block == blk) & (P.timepoint == tp)].sort_values("T_group", ascending=False)
            if d.empty: continue
            xs = x + np.arange(len(d)); bottom = np.zeros(len(d))
            for p in order:
                v = 100 * d[p].values
                ax.bar(xs, v, bottom=bottom, width=1.0, color=col[p], lw=0, align="edge"); bottom += v
            ax.plot([x + 0.15, x + len(d) - 0.15], [-1.5, -1.5], color=INK2, lw=1.0, clip_on=False, solid_capstyle="butt")
            ticks.append((x + len(d) / 2, f"{LAB.get(tp, tp.replace('m off', ' mo off'))} ({len(d)})"))
            x += len(d) + gap_tp
        blocks.append((b0, x - gap_tp, blk)); x += gap_block
    ax.set_xlim(-0.5, x - gap_block + 0.5); ax.set_ylim(0, 100)
    ax.set_xticks([t[0] for t in ticks]); ax.set_xticklabels([t[1] for t in ticks], rotation=90, fontsize=6.0)
    ax.tick_params(axis="x", length=0, pad=5)
    for b0, b1, blk in blocks:
        ax.annotate("", xy=(b0, -0.38), xytext=(b1, -0.38), xycoords=("data", "axes fraction"),
                    arrowprops=dict(arrowstyle="-", color=INK, lw=1.2))
        ax.text((b0 + b1) / 2, -0.41, blk if blk.startswith("Medullo") else "Other\nembryonal",
                transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=7.6)
    ax.set_ylabel("Contribution (%)")
    handles = [Patch(facecolor=col[p], label=L.loc[p, "label"]) for p in order[::-1]]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.01, 1.02), fontsize=6.2, handlelength=1.0,
              handleheight=0.9, borderaxespad=0.2)
    panel_tag(ax, "A", dx=-0.08, dy=1.1)

    # B-F the profiles: spectrum, terminal-base share, sequence logo
    motifs = sorted(W.index)
    fp = FontProperties(family="DejaVu Sans", weight="bold")
    def pos_freqs(w):
        out = []
        for i in range(4):
            f = {b: w[[m for m in motifs if m[i] == b]].sum() for b in "ACGT"}; s = sum(f.values())
            out.append({b: v / s for b, v in f.items()})
        return out
    def info(f): return 2 + sum(v * np.log2(v) for v in f.values() if v > 0)
    panels = sorted(W.columns, key=lambda c: int(c[1:]))            # P1, P2, ... in order
    ic_max = max(info(f) for p in panels for f in pos_freqs(W[p]))
    ymax = 100 * W.values.max() * 1.12
    for j, p in enumerate(panels):
        row = gsP[j].subgridspec(1, 3, width_ratios=[6.2, 1.0, 1.0], wspace=0.35)
        ax = clean(fig.add_subplot(row[0]), grid="y")
        ax.bar(np.arange(256), 100 * W.loc[motifs, p].values, width=0.8, color=col[p], lw=0)
        for k, b in enumerate("ACGT"):
            ax.plot([k * 64 + 1, k * 64 + 63], [ymax * 0.98] * 2, color=AXIS, lw=2.2, solid_capstyle="butt")
            ax.text(k * 64 + 32, ymax, f"{b}-end", ha="center", va="bottom", fontsize=6.0, color=INK2)
            if k: ax.axvline(k * 64 - 0.5, color=GRID, lw=0.6, zorder=0)
        ax.set_xlim(-1, 256); ax.set_ylim(0, ymax * 1.12); ax.set_xticks([])
        ax.set_ylabel("Freq. (%)", fontsize=6.6)
        ax.text(0, 1.13, L.loc[p, "label"], transform=ax.transAxes, fontsize=7.4, fontweight="bold", va="bottom")
        if j == len(panels) - 1: ax.set_xlabel("4-mer end motif (n = 256), grouped by 5' terminal base")
        panel_tag(ax, "BCDEF"[j], dx=-0.075, dy=1.3)
        ax2 = clean(fig.add_subplot(row[1]), grid="x")
        ax2.barh(range(4)[::-1], [100 * W.loc[[m for m in motifs if m[0] == b], p].sum() for b in "ACGT"],
                 color=col[p], height=0.7, lw=0)
        ax2.set_yticks(range(4)[::-1]); ax2.set_yticklabels([f"{b}-end" for b in "ACGT"], fontsize=5.8)
        ax2.set_xlim(0, 50); ax2.set_xticks([0, 25, 50]); ax2.tick_params(labelsize=5.8)
        if j == len(panels) - 1: ax2.set_xlabel("Share (%)", fontsize=6.2)
        ax3 = clean(fig.add_subplot(row[2]), grid=False)
        for i, f in enumerate(pos_freqs(W[p])):
            ic = info(f); y = 0
            for b, v in sorted(f.items(), key=lambda kv: kv[1]):
                h = v * ic
                if h < 1e-4: continue
                tp_ = TextPath((0, 0), b, size=1, prop=fp); bb = tp_.get_extents()
                tr = mtrans.Affine2D().translate(-bb.x0, -bb.y0).scale(0.86 / bb.width, h / bb.height).translate(i + 1 - 0.43, y)
                ax3.add_patch(PathPatch(tr.transform_path(tp_), color=INK2, lw=0)); y += h
        ax3.set_xlim(0.4, 4.6); ax3.set_ylim(0, ic_max * 1.05)
        ax3.set_xticks([1, 2, 3, 4]); ax3.tick_params(labelsize=5.8); ax3.set_ylabel("Bits", fontsize=6.2)
        if j == len(panels) - 1: ax3.set_xlabel("Position", fontsize=6.2)

    fig.suptitle("Figure S3.  End-motif profile contributions by timepoint, and the five CSF profiles",
                 x=0.02, ha="left", fontsize=9, fontweight="bold", y=0.99)
    fig.savefig(FIG / "fig_s4_profiles.png", bbox_inches="tight"); plt.close(fig); print("figure S4 done")

figure_s4_profiles()

# ================================================================ FIGURE S5 (NMF rank selection)
def figure_s5_nmf_rank():
    RS = pd.read_csv(R / "nmf_rank_survey.tsv", sep="\t")
    RC = pd.read_csv(R / "nmf_rank_choice.tsv", sep="\t")
    k_stab = int(RC.loc[RC.criterion.str.startswith("stability"), "rank"].iloc[0])
    k_res = int(RC.loc[RC.criterion.str.startswith("residual"), "rank"].iloc[0])
    obs = RS[RS.data == "observed"].set_index("rank"); rnd = RS[RS.data == "randomised"].set_index("rank")

    fig = plt.figure(figsize=(7.2, 2.9))
    gs = fig.add_gridspec(1, 2, wspace=0.42, left=0.08, right=0.985, top=0.8, bottom=0.17)

    # A consensus stability measures
    ax = clean(fig.add_subplot(gs[0, 0]))
    for col, c, lab in [("cophenetic", BLUE, "Cophenetic"), ("dispersion", ORANGE, "Dispersion"),
                        ("silhouette_consensus", AQUA, "Silhouette")]:
        ax.plot(obs.index, obs[col], color=c, lw=1.6, marker="o", ms=3.2, mec="white", mew=0.6, label=lab)
    ax.plot(rnd.index, rnd.cophenetic, color=MUTED, lw=1.2, ls="--", label="Randomised")
    ax.axvline(k_stab, color=INK2, lw=0.8, ls=":")
    ax.text(k_stab + 0.15, 1.035, f"stability rank {k_stab}", fontsize=6.0, color=INK2, va="bottom")
    ax.set_xticks(obs.index); ax.set_xlabel("Rank"); ax.set_ylabel("Consensus measure")
    ax.legend(loc="lower left", fontsize=6.0, handlelength=1.1, borderaxespad=0.1, labelspacing=0.3)
    ax.set_ylim(0.3, 1.02)
    panel_tag(ax, "A", dx=-0.2)

    # B residual reduction per added profile
    ax = clean(fig.add_subplot(gs[0, 1]))
    o = obs.dropna(subset=["rss_drop"]); r_ = rnd.dropna(subset=["rss_drop"])
    ax.plot(o.index, o.rss_drop * 1e3, color=BLUE, lw=1.6, marker="o", ms=3.2, mec="white", mew=0.6, label="Observed")
    ax.plot(r_.index, r_.rss_drop * 1e3, color=MUTED, lw=1.2, ls="--", label="Randomised")
    ax.axvline(k_res, color=INK2, lw=0.8, ls=":")
    ax.text(k_res + 0.2, 13.4, f"residual rank {k_res}", fontsize=6.0, color=INK2, va="bottom")
    ax.set_xticks(obs.index); ax.set_xlabel("Rank k")
    ax.set_ylabel("Residual reduction, k$-$1 to k ($\\times$10$^{-3}$)")
    ax.legend(loc="center right", fontsize=6.2)
    panel_tag(ax, "B", dx=-0.2)

    fig.suptitle("Figure S2.  Choice of factorisation rank",
                 x=0.02, ha="left", fontsize=9, fontweight="bold", y=1.0)
    fig.savefig(FIG / "fig_s5_nmf_rank.png", bbox_inches="tight"); plt.close(fig); print("figure S5 done")

figure_s5_nmf_rank()


# ================================================================ FIGURE S3
# End-motif spectra by treatment phase, in the style of Jiang et al. PNAS 2020 Fig. 2.
# Medulloblastoma libraries only: the join against S (crossfit scores) enforces that,
# since S is the 468-library / 121-patient medulloblastoma analysis set.
BASE_COL = {"A": BLUE, "C": RED, "G": AQUA, "T": YELLOW}

def figure_spectrum():
    C = pd.read_csv(R / "motif5_clr.tsv", sep="\t").set_index("sample")
    P = np.exp(C); P = P.div(P.sum(axis=1), axis=0) * 100.0      # CLR -> percent
    P = P.join(S.set_index("sample")[["timepoint"]], how="inner")  # medulloblastoma only
    motifs = sorted(C.columns)                                    # AAAA .. TTTT
    idx = {m: i for i, m in enumerate(motifs)}

    # top 10 replicated motifs by mid-chemotherapy significance
    M = pd.read_csv(R / "per_motif_treatment_effects.tsv", sep="\t")
    M = M[M.replicated.isin(["up", "down"])]
    top = M.reindex(M.mid_lmm_q.sort_values().index).head(10)
    top = top.sort_values("motif", key=lambda s: s.map(idx))
    sel = list(top.motif); direction = dict(zip(top.motif, top.replicated))

    phases = [("baseline", "Baseline"), ("post-rt", "Post-radiotherapy"),
              ("mid-chemo", "Mid-chemotherapy"), ("end-tx", "End of treatment")]
    YMAX, BAND = 2.00, 1.82
    DIR_COL = {"up": RED, "down": BLUE}

    fig = plt.figure(figsize=(7.2, 10.4))
    outer = fig.add_gridspec(4, 2, width_ratios=[4.6, 1.0], hspace=0.95, wspace=0.26,
                             left=0.085, right=0.985, top=0.925, bottom=0.095)
    for row, (tp, lab) in enumerate(phases):
        sub = P[P.timepoint == tp]
        m = sub[motifs].mean(axis=0)
        n = len(sub)

        ax = clean(fig.add_subplot(outer[row, 0]))
        ax.bar(range(256), m.values, width=1.0,
               color=[BASE_COL[x[0]] for x in motifs], lw=0)
        # emphasise the selected motifs in every panel
        for mo in sel:
            i = idx[mo]
            ax.bar([i], [m[mo]], width=1.0, color=BASE_COL[mo[0]],
                   edgecolor=INK, lw=0.6, zorder=3)
        ax.set_xlim(-1, 256); ax.set_ylim(0, YMAX)
        ax.set_ylabel("Frequency (%)")
        ax.set_yticks([0, 0.5, 1.0, 1.5, 2.0])
        # The top 10 motifs are named vertically beneath the axis, coloured by direction.
        # Several are only one or two positions apart, so labels are spread to a minimum
        # spacing and a hairline connects each back to its true position.
        ax.set_xticks([])
        lxs = []
        for mo in sel:
            want = float(idx[mo])
            lxs.append(want if not lxs else max(want, lxs[-1] + 6.5))
        for mo, lx in zip(sel, lxs):
            col = DIR_COL[direction[mo]]
            ax.plot([idx[mo], lx], [-0.012 * YMAX, -0.105 * YMAX], lw=0.4,
                    color=col, alpha=0.65, zorder=2, clip_on=False)
            ax.text(lx, -0.125 * YMAX, mo, rotation=90, ha="center", va="top",
                    fontsize=5.9, color=col, fontweight="semibold", clip_on=False)
        ax.set_xlabel("4-mer motif (n = 256)", labelpad=30)
        ax.set_title(f"{lab}  (n = {n})", fontsize=8.0, color=INK, pad=22)

        for k, b in enumerate("ACGT"):
            ax.add_patch(plt.Rectangle((k * 64, BAND), 64, 0.085, color=BASE_COL[b],
                                       lw=0, clip_on=False, zorder=4))
            ax.text(k * 64 + 32, BAND + 0.115, f"{b}-end", ha="center", va="bottom",
                    fontsize=6.6, fontweight="bold", color=INK, zorder=5)
        panel_tag(ax, "ABCD"[row], dx=-0.105, dy=1.30)

        # per-base aggregate
        agg = {b: m[[x for x in motifs if x[0] == b]].sum() for b in "ACGT"}
        cell = outer[row, 1].subgridspec(3, 1, height_ratios=[1.0, 2.0, 1.0])[1]
        axb = clean(fig.add_subplot(cell), grid="x")
        axb.barh(list(range(4)), [agg[b] for b in "ACGT"],
                 color=[BASE_COL[b] for b in "ACGT"], height=0.66, lw=0)
        axb.set_yticks(list(range(4)))
        axb.set_yticklabels([f"{b}-end" for b in "ACGT"], fontsize=6.4)
        axb.invert_yaxis()
        axb.set_xlim(0, 40); axb.set_xticks([0, 20, 40])
        axb.tick_params(labelsize=6.2)
        axb.set_xlabel("Frequency (%)", fontsize=6.6, labelpad=1)

    fig.suptitle("Cell-free DNA 5′ end-motif spectra by treatment phase (not placed)",
                 fontsize=9.6, y=0.982, color=INK)
    fig.text(0.085, 0.022,
             "Named on the axis are the 10 most significant of the 148 motifs that replicate at "
             "both on-treatment timepoints.\nRed, increased on treatment; blue, decreased. Bar "
             "colour denotes the 5′ terminal base and is unrelated to direction.",
             fontsize=6.6, color=INK2, ha="left", va="top")
    fig.savefig(FIG / "fig_spectrum.png", bbox_inches="tight")
    plt.close(fig)
    print("figure spectrum done:", ", ".join(sel))

figure_spectrum()


# ================================================================ WORKFLOW
# Study workflow in stacked stages (style after Fig. 4 of Markowitz et al., npj Precis Oncol
# 2025). Kept to what a reader needs; counts are read from the analysis tables.
def figure_workflow():
    from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle, Polygon
    NM = pd.read_csv(R / "nonmb_locked_scores.tsv", sep="\t")
    n_lib, n_pat = len(S), S.patient.nunique()
    n_tp = S.timepoint.value_counts()
    n_later = n_lib - n_tp[["baseline", "post-rt", "mid-chemo"]].sum()

    fig = plt.figure(figsize=(7.2, 6.6))
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 100); ax.set_ylim(6, 95.5); ax.axis("off")
    ax.text(9, 94.4, "Figure 6.  Study workflow", ha="left", va="center", fontsize=9,
            fontweight="bold", color=INK)
    BAND, EDGE = "#ececea", INK

    def band(y0, y1, title):
        ax.add_patch(Rectangle((9, y0), 82, y1 - y0, fc=BAND, ec=EDGE, lw=1.2, zorder=0))
        ax.text(10.2, y1 - 1.0, title, ha="left", va="top", fontsize=8.2, fontweight="bold",
                color=INK, linespacing=1.15, zorder=5)

    def node(x, y, w, h, text, fs=6.9, bold=False):
        ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h,
                                    boxstyle="round,pad=0,rounding_size=1.4",
                                    fc="white", ec=EDGE, lw=1.0, zorder=3))
        ax.text(x, y, text, ha="center", va="center", fontsize=fs, color=INK, zorder=4,
                fontweight=("bold" if bold else "normal"), linespacing=1.3)

    def arrow(pts):
        pts = np.asarray(pts, float)
        if len(pts) > 2:
            ax.plot(pts[:-1, 0], pts[:-1, 1], color=INK, lw=2.0, solid_capstyle="butt", zorder=2)
        ax.add_patch(FancyArrowPatch(tuple(pts[-2]), tuple(pts[-1]), arrowstyle="-|>",
                                     mutation_scale=9, lw=2.0, color=INK, zorder=2,
                                     shrinkA=0, shrinkB=0))

    def tri(y):
        ax.add_patch(Polygon([[47.5, y + 0.9], [52.5, y + 0.9], [50, y - 1.1]], closed=True,
                             fc=INK, ec=INK, zorder=6))

    # ---------------- 1. data
    band(72, 93, "Data")
    node(40, 88, 38, 6, f"CSF cell-free DNA, low-pass whole-genome sequencing\n"
                         f"SJMB03 trial  \u00b7  {n_lib} libraries  \u00b7  {n_pat} patients")
    node(78.5, 88, 19, 6, "Clinical record")
    arrow([(33, 85), (33, 83.2), (24, 83.2), (24, 81.4)])
    arrow([(47, 85), (47, 83.2), (52, 83.2), (52, 81.4)])
    arrow([(78.5, 85), (78.5, 81.4)])
    node(24, 77.8, 24, 7.2, "End-motif frequencies\n256 four-base motifs at\nthe 5\u2032 end of each fragment", fs=6.6)
    node(52, 77.8, 20, 7.2, "Tumour fraction\n(ichorCNA)", fs=6.6)
    node(78.5, 77.8, 19, 7.2, "Timepoint and\nMRD status", fs=6.6)
    tri(72)

    # ---------------- 2. design
    band(56, 72, "Design")
    tl = [(21, "Baseline\nafter surgery", n_tp["baseline"], TP_COL["baseline"]),
          (40.5, "Post-radiotherapy\nbefore chemotherapy", n_tp["post-rt"], TP_COL["post-rt"]),
          (60, "Mid-chemotherapy\nafter 2 of 4 cycles", n_tp["mid-chemo"], TP_COL["mid-chemo"]),
          (79.5, "End of therapy\nand surveillance", n_later, "#8a8d91")]
    for x, lab, n, col in tl:
        node(x, 64.8, 17, 8.4, f"{lab}\nn = {n}", fs=6.4)
        ax.add_patch(Rectangle((x - 8.5 + 0.9, 64.8 - 4.2 + 0.6), 0.8, 7.2, fc=col, ec="none", zorder=4))
    for x0, x1 in [(29.5, 32), (49, 51.5), (68.5, 71)]:
        arrow([(x0, 64.8), (x1, 64.8)])
    ax.text(50, 57.9, "Each follow-up sample is compared with the same patient\u2019s own baseline",
            ha="center", fontsize=6.6, fontstyle="italic", color=INK2, zorder=5)
    tri(56)

    # ---------------- 3. analysis
    band(26, 56, "Analysis")
    ax.text(29, 51.2, "Which motifs change?", ha="center", fontsize=7.4, fontweight="bold", color=INK)
    ax.text(70, 51.2, "Is the change detectable in unseen patients?", ha="center", fontsize=7.4,
            fontweight="bold", color=INK)
    node(29, 43.8, 34, 8.2, "Mixed model for each motif\ntimepoint effect, adjusted for tumour\nfraction, coverage and subgroup")
    node(29, 33.4, 34, 7.2, "NMF end-motif profiles (rank 5)\nrecurring motif programmes")
    ax.text(29, 28.2, "all patients, descriptive", ha="center", fontsize=6.3, fontstyle="italic", color=INK2)
    node(70, 43.8, 34, 8.2, "Patient-level cross-fitting (5 folds)\nmotif weights learned without\nthe patient being scored")
    arrow([(70, 39.7), (70, 37.0)])
    node(70, 33.4, 34, 7.2, "Held-out score against the\npatient\u2019s own baseline")
    arrow([(87, 33.4), (89.0, 33.4), (89.0, 43.8), (87.0, 43.8)])
    ax.text(70, 28.2, "repeated for each of the 5 folds", ha="center", fontsize=6.3,
            fontstyle="italic", color=INK2)
    tri(26)

    # ---------------- 4. robustness and interpretation
    band(7, 26, "Robustness and\ninterpretation")
    boxes = ["Fragment-length\nstrata and\ndeduplication",
             "Tumour fraction and\nlow-tumour pairs",
             "Treatment windows\nand persistence\nthrough surveillance",
             f"Other embryonal\ntumours (n = {NM.patient.nunique()}),\nweights not refitted"]
    for i, t in enumerate(boxes):
        node(21 + i * 19.5, 14.2, 17.5, 9.2, t, fs=6.5)

    fig.savefig(FIG / "fig_workflow.png", bbox_inches="tight")
    plt.close(fig); print("figure workflow done")

figure_workflow()
