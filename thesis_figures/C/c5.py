"""C5 - how each objective term trades off against total fitness, across every
candidate evaluated in the 18-cell calibration matrix.

fitness = 1.0*sse_mac + 0.5*sse_myo + 0.5*sse_range_mac + 0.25*sse_range_myo
(config.py W_MAC/W_MYO/W_RANGE_MAC/W_RANGE_MYO; width terms are 0 here - not yet
a free dimension in this matrix). One panel per term, not one multi-series
scatter: the validated palette's all-pairs cap is 3 series, and 4 terms would
exceed it.

Run: /opt/anaconda3/bin/python thesis_figures/C/c5.py
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import glob

import pandas as pd

import style

CALIB_DIR = style.REPO_ROOT / "Data" / "calibration_matrix"

TERMS = ["sse_mac", "sse_myo", "sse_range_mac", "sse_range_myo"]
TERM_WEIGHTS = {"sse_mac": 1.0, "sse_myo": 0.5, "sse_range_mac": 0.5, "sse_range_myo": 0.25}
TERM_LABELS = {
    "sse_mac": r"$w{=}1.0$: macrophage SSE",
    "sse_myo": r"$w{=}0.5$: myofibroblast SSE",
    "sse_range_mac": r"$w{=}0.5$: macrophage range penalty",
    "sse_range_myo": r"$w{=}0.25$: myofibroblast range penalty",
}


def load_all_candidates():
    cells = sorted(p.split("_calib_out_full_")[-1] for p in
                   glob.glob(str(CALIB_DIR / "_calib_out_full_*"))
                   if not p.endswith((".tar.gz", ".csv", ".sh")) and "timeseries" not in p)
    frames = [pd.read_csv(CALIB_DIR / f"_calib_out_full_{c}" / "ensemble.csv") for c in cells]
    return pd.concat(frames, ignore_index=True)


def plot(df):
    import matplotlib.pyplot as plt
    style.apply()
    f, axes = plt.subplots(2, 2, figsize=(style.FULL, style.FULL * 0.85))
    flat = [a for row in axes for a in row]

    for ax, term in zip(flat, TERMS):
        ax.scatter(df[term], df["fitness"], s=5, alpha=0.25, color=style.SLOTS[0],
                   edgecolors="none")
        ax.set_xlabel(TERM_LABELS[term], fontsize=8)
        ax.set_ylabel("Total fitness")
        ax.set_xscale("symlog", linthresh=0.1)
        ax.set_yscale("log")

    f.tight_layout()
    return style.save(f, "C5_objective_terms")


if __name__ == "__main__":
    df = load_all_candidates()
    print(f"{len(df)} candidates across 18 matrix cells")
    for p in plot(df):
        print("wrote", p)
