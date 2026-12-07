#!/usr/bin/env python3
"""
28_size_decov_pivot.py

Step 1: derive the intra/inter-nucleosomal pivot empirically from pooled
baseline pediatric CSF cfDNA. Zhou et al. define 159 bp in plasma (median
167 bp). Pediatric CSF is a different regime (median 154 bp; more pronounced
10 bp oscillation) and their CSF fit relied on 13 pooled samples.

Approach: pool baseline MB CSF histograms, run an unconstrained fit with a
wide candidate peak grid, and report where the component near the plasma
pivot actually lands in our data.
"""

import argparse
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO / "cfDNA_size_deconvolution"))
from size_decov import peak_decov  # noqa: E402

WIDE_PEAKS = [60, 70, 80, 90, 101, 111, 121, 131, 141, 151, 159, 167, 177, 188, 199, 210]
SIZE_LO, SIZE_HI = 50, 250
MB_SUBTYPES = {"SHH", "G3", "G4", "WNT"}


def load_baseline_samples(clinical_map_path):
    """Return the set of baseline MB sample IDs to pool."""
    m = pd.read_csv(clinical_map_path, sep="\t")
    return set(m.loc[(m["molecular_timepoint"] == "baseline") &
                     (m["subtype"].isin(MB_SUBTYPES)), "sample"].tolist())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--hist", default="data/fraglen_histogram.tsv")
    ap.add_argument("--clinical_map", default="data/clinical_sample_map.tsv")
    ap.add_argument("--out_pooled", default="data/size_decov_pooled_baseline.tsv")
    ap.add_argument("--out_grid", default="data/size_decov_center_grid.tsv")
    args = ap.parse_args()

    baseline_ids = load_baseline_samples(args.clinical_map)
    hist = pd.read_csv(args.hist, sep="\t")
    sample_col = hist.columns[0]
    len_cols = [c for c in hist.columns[1:] if str(c).isdigit()]
    lengths = np.array([int(c) for c in len_cols])
    mask = (lengths >= SIZE_LO) & (lengths <= SIZE_HI)
    lengths_w = lengths[mask]

    is_baseline = hist[sample_col].isin(baseline_ids)
    print(f"Pooling {int(is_baseline.sum())}/{len(hist)} baseline MB samples", file=sys.stderr)
    baseline_hist = hist.loc[is_baseline, len_cols].to_numpy(dtype=float)
    pooled_counts = baseline_hist.sum(axis=0)[mask]
    total = int(pooled_counts.sum())
    print(f"Pooled total fragments in 50-250 bp: {total:,}", file=sys.stderr)

    # Save the pooled histogram itself for downstream inspection.
    pd.DataFrame({"length": lengths_w, "count": pooled_counts}).to_csv(
        args.out_pooled, sep="\t", index=False
    )

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        pars = peak_decov(lengths_w.tolist(), pooled_counts.tolist(),
                          WIDE_PEAKS, max_scale=8)

    grid = pd.DataFrame(pars, columns=["loc", "scale", "amp"])
    grid = grid.sort_values("loc").reset_index(drop=True)
    grid["gap_to_next"] = grid["loc"].shift(-1) - grid["loc"]
    grid.to_csv(args.out_grid, sep="\t", index=False)

    # Report: look for the component nearest the plasma 159 bp pivot and any
    # ~8 bp offset from the surrounding 10 bp ladder.
    print("\n=== Pooled baseline component grid ===", file=sys.stderr)
    print(grid.to_string(index=False), file=sys.stderr)
    nucleosome_ladder = grid.loc[grid["loc"].between(140, 210)].copy()
    if len(nucleosome_ladder) >= 3:
        # look for the component with the smallest 10 bp deviation from its neighbours' interval
        gaps = np.diff(nucleosome_ladder["loc"].to_numpy())
        typical = float(np.median(gaps))
        deviations = np.abs(gaps - typical)
        pivot_idx = int(np.argmax(deviations))
        pivot = float(nucleosome_ladder.iloc[pivot_idx + 1]["loc"])
        print(f"\nEmpirical pivot candidate: {pivot:.2f} bp "
              f"(median inter-component gap = {typical:.2f} bp; "
              f"largest deviation = {deviations.max():.2f} bp)", file=sys.stderr)
    else:
        print("\nNot enough components in 140-210 bp to infer a pivot", file=sys.stderr)


if __name__ == "__main__":
    main()
