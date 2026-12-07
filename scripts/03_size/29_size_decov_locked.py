#!/usr/bin/env python3
"""
29_size_decov_locked.py

Step 2: refit every sample with the component center grid FIXED to the values
derived from the pooled baseline in step 1. Only amplitude and scale are
learned per sample, with L2 regularisation on scales and paired-scale links
inherited from Zhou et al.

Fixing centers eliminates the ~1/3 of degrees of freedom that were most
sensitive to library depth. This is the version of the ratios that gets
carried forward to the LMM and bootstrap harness.
"""

import argparse
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO / "cfDNA_size_deconvolution"))
# We reimplement the L2 fitter with fixed centers rather than monkey-patching.

SIZE_LO, SIZE_HI = 50, 250


MIN_AMP_IN_GRID = 1e-4  # drop pooled components with essentially zero amp
DEFAULT_MAX_SCALE = 8   # Zhou et al published value


def peak_decov_locked(x_size, y_freq, peaks_cen, min_scale=2, max_scale=8, lam=0.00002):
    """Zhou's L2-regularised fitter with centers held fixed."""
    from lmfit import Minimizer, Parameters
    from lmfit.lineshapes import lorentzian

    x_size = np.array(x_size)
    y_freq = np.array(y_freq) / sum(y_freq) * 100.0
    peaks_cen = sorted(peaks_cen)

    def residual(pars, x, data):
        model = None
        for peak in peaks_cen:
            mod = lorentzian(
                x,
                pars[f"peak{peak}_amplitude"],
                pars[f"peak{peak}_center"],
                pars[f"peak{peak}_sigma"],
            )
            model = mod if model is None else model + mod
        sigmas = []
        for peak in peaks_cen:
            name = f"peak{peak}_sigma"
            if name in pars and not pars[name].expr:
                sigmas.append(pars[name].value)
        sigmas = np.array(sigmas)
        return model - data + lam * np.sum(sigmas) ** 2

    pfit = Parameters()
    for peak in peaks_cen:
        pfit.add(name=f"peak{peak}_amplitude", min=0.01)
        pfit.add(name=f"peak{peak}_center", value=peak, vary=False)

        # Paired-scale constraints, exactly as in Zhou's L2 function.
        if 60 in peaks_cen and 70 in peaks_cen and peak == 70:
            pfit.add(name=f"peak{peak}_sigma", expr="peak60_sigma")
        elif 90 in peaks_cen and 80 in peaks_cen and peak == 90:
            pfit.add(name=f"peak{peak}_sigma", expr="peak80_sigma")
        elif 111 in peaks_cen and 101 in peaks_cen and peak == 111:
            pfit.add(name=f"peak{peak}_sigma", expr="peak101_sigma")
        elif 131 in peaks_cen and 121 in peaks_cen and peak == 131:
            pfit.add(name=f"peak{peak}_sigma", expr="peak121_sigma")
        elif 151 in peaks_cen and 141 in peaks_cen and peak == 151:
            pfit.add(name=f"peak{peak}_sigma", expr="peak141_sigma")
        elif peak >= 177 and 167 in peaks_cen:
            pfit.add(name=f"peak{peak}_sigma", expr="peak167_sigma")
        else:
            pfit.add(name=f"peak{peak}_sigma", min=min_scale, max=max_scale)

    mini = Minimizer(residual, pfit, fcn_args=(x_size, y_freq))
    result = mini.least_squares()
    pars = result.params
    return [
        (pars[f"peak{p}_center"].value,
         pars[f"peak{p}_sigma"].value,
         pars[f"peak{p}_amplitude"].value)
        for p in peaks_cen
    ]


def intra_inter_with_pivot(pars, pivot):
    intra_amp, inter_amp, intra_scale, inter_scale = [], [], [], []
    for loc, scale, amp in pars:
        if loc < pivot:
            intra_amp.append(amp); intra_scale.append(scale)
        else:
            inter_amp.append(amp); inter_scale.append(scale)
    if not intra_amp or not inter_amp:
        return np.nan, np.nan
    amp_r = float(np.mean(intra_amp) / np.mean(inter_amp))
    ent_r = float(
        np.mean(np.log(4 * np.pi * np.array(intra_scale)))
        / np.mean(np.log(4 * np.pi * np.array(inter_scale)))
    )
    return amp_r, ent_r


def lorentz_r2(x, y_pct, pars):
    model = np.zeros_like(x, dtype=float)
    for loc, scale, amp in pars:
        model += amp / (np.pi * scale * (1 + ((x - loc) / scale) ** 2))
    ss_res = float(np.sum((y_pct - model) ** 2))
    ss_tot = float(np.sum((y_pct - y_pct.mean()) ** 2))
    return 1 - ss_res / ss_tot if ss_tot > 0 else np.nan


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--hist", default="data/fraglen_histogram.tsv")
    ap.add_argument("--grid", default="data/size_decov_center_grid.tsv",
                    help="output of 28_size_decov_pivot.py")
    ap.add_argument("--pivot", type=float, default=None,
                    help="intra/inter cutoff bp; default = auto-derived from grid")
    ap.add_argument("--min_frags", type=int, default=1_000_000,
                    help="depth floor from 27_size_decov_feasibility.py")
    ap.add_argument("--max_scale", type=float, default=DEFAULT_MAX_SCALE,
                    help="sigma upper bound; Zhou uses 8")
    ap.add_argument("--out_components",
                    default="data/size_decov_locked_components.tsv")
    ap.add_argument("--out_ratios",
                    default="data/size_decov_locked_ratios.tsv")
    args = ap.parse_args()

    grid_df = pd.read_csv(args.grid, sep="\t")
    # Drop pooled components whose amplitude is numerically zero (the
    # unconstrained fit puts these below the adapter-length cutoff, ~50-90 bp
    # in our CSF data). Round each surviving center to the nearest integer.
    grid_df = grid_df.loc[grid_df["amp"] > MIN_AMP_IN_GRID]
    peak_centers = sorted({int(round(x)) for x in grid_df["loc"].tolist()})
    print(f"Locked center grid ({len(peak_centers)} peaks): {peak_centers}",
          file=sys.stderr)

    if args.pivot is None:
        # Adopt the plasma-derived 159 bp unless the empirical grid has an
        # obvious off-ladder component below it. If a locked center lies in
        # 155-162 bp inclusive, use it; else use 159.
        candidate = [p for p in peak_centers if 155 <= p <= 162]
        pivot = float(candidate[0]) if candidate else 159.0
    else:
        pivot = float(args.pivot)
    print(f"Intra/inter pivot = {pivot} bp", file=sys.stderr)

    hist = pd.read_csv(args.hist, sep="\t")
    sample_col = hist.columns[0]
    len_cols = [c for c in hist.columns[1:] if str(c).isdigit()]
    lengths = np.array([int(c) for c in len_cols])
    mask = (lengths >= SIZE_LO) & (lengths <= SIZE_HI)
    x_w = lengths[mask]
    count_matrix = hist[len_cols].to_numpy(dtype=float)
    samples = hist[sample_col].tolist()

    comp_rows, ratio_rows = [], []
    n = len(samples)
    for i, sample in enumerate(samples):
        counts_w = count_matrix[i][mask]
        n_frags = int(counts_w.sum())
        if n_frags < args.min_frags:
            ratio_rows.append({"sample": sample, "amp_ratio": np.nan,
                               "entropy_ratio": np.nan, "r2": np.nan,
                               "n_frags": n_frags, "qc_pass": False,
                               "fail_reason": "low_depth"})
            continue
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                pars = peak_decov_locked(x_w.tolist(), counts_w.tolist(),
                                         peak_centers, max_scale=args.max_scale)
        except Exception as e:
            ratio_rows.append({"sample": sample, "amp_ratio": np.nan,
                               "entropy_ratio": np.nan, "r2": np.nan,
                               "n_frags": n_frags, "qc_pass": False,
                               "fail_reason": f"fit_error:{type(e).__name__}"})
            continue
        y_pct = counts_w / counts_w.sum() * 100.0
        r2 = lorentz_r2(x_w, y_pct, pars)
        a_r, h_r = intra_inter_with_pivot(pars, pivot)
        ratio_rows.append({"sample": sample, "amp_ratio": a_r,
                           "entropy_ratio": h_r, "r2": r2,
                           "n_frags": n_frags, "qc_pass": True,
                           "fail_reason": ""})
        for loc, scale, amp in pars:
            comp_rows.append({"sample": sample, "loc": float(loc),
                              "scale": float(scale), "amp": float(amp)})
        done = i + 1
        if done % 25 == 0 or done == n:
            print(f"  fit {done}/{n}", file=sys.stderr, flush=True)

    pd.DataFrame(comp_rows).to_csv(args.out_components, sep="\t", index=False)
    ratios = pd.DataFrame(ratio_rows)
    ratios.to_csv(args.out_ratios, sep="\t", index=False)

    ok = ratios.loc[ratios["qc_pass"] == True]
    print(f"\nLocked-center fits: {len(ok)}/{len(ratios)} pass QC.", file=sys.stderr)
    if len(ok):
        print(f"  median R2 = {ok['r2'].median():.4f} "
              f"(Q25 {ok['r2'].quantile(0.25):.4f} / "
              f"Q75 {ok['r2'].quantile(0.75):.4f})", file=sys.stderr)
        print(f"  median amp_ratio = {ok['amp_ratio'].median():.3f}, "
              f"median entropy_ratio = {ok['entropy_ratio'].median():.3f}",
              file=sys.stderr)


if __name__ == "__main__":
    main()
