"""C2 - CMA-ES convergence across the 18-cell calibration matrix.

18 lines on one axes is unreadable, so this makes two views:
  - panels: 3x3 grid (rows = range preset, cols = timing), 2 lines/panel
    (scale on/off) - the readable default.
  - overlay: all 18 on one axes, colour = range preset, linestyle = scale
    mode, for a single at-a-glance comparison.

Run: /opt/anaconda3/bin/python thesis_figures/C/c2.py
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import matplotlib.pyplot as plt
import pandas as pd

import style

CALIB_DIR = style.REPO_ROOT / "Data" / "calibration_matrix"

RANGES = ["rangeheavy", "rangeoff", "rangebase"]
SCALES = ["scaleson", "scalesoff"]
TIMINGS = ["baseline", "early", "late"]
RANGE_LABELS = {"rangeheavy": "range: heavy", "rangeoff": "range: off",
                "rangebase": "range: base"}
SCALE_LABELS = {"scaleson": "scales on", "scalesoff": "scales off"}


def load(label):
    return pd.read_csv(CALIB_DIR / f"_calib_out_full_{label}" / "ensemble.csv")


def best_so_far(df):
    """Best (lowest) fitness seen up to and including each generation."""
    return df.groupby("gen")["fitness"].min().sort_index().cummin()


def plot_panels():
    style.apply()
    f, fig_axes = plt.subplots(3, 3, figsize=(style.FULL, style.FULL * 0.95),
                               sharex=True, sharey=True)
    for i, rng in enumerate(RANGES):
        for j, timing in enumerate(TIMINGS):
            ax = fig_axes[i][j]
            for k, scale in enumerate(SCALES):
                label = f"{rng}_{scale}_{timing}"
                curve = best_so_far(load(label))
                ax.plot(curve.index, curve.values, color=style.SLOTS[0 if scale == "scaleson" else 1],
                        linestyle="-" if scale == "scaleson" else "--",
                        marker=style.MARKERS[0] if scale == "scaleson" else style.MARKERS[1],
                        markersize=4, label=SCALE_LABELS[scale])
            ax.set_yscale("log")
            if i == 0:
                ax.set_title(timing, fontsize=9)
            if j == 0:
                ax.set_ylabel(RANGE_LABELS[rng], fontsize=8)
            if i == 2:
                ax.set_xlabel("Generation")
    handles, labels = fig_axes[0][0].get_legend_handles_labels()
    f.legend(handles, labels, loc="lower center", ncol=2, bbox_to_anchor=(0.5, -0.02))
    return style.save(f, "C2_panels")


def plot_overlay():
    f, ax = style.fig()
    for i, rng in enumerate(RANGES):
        for scale in SCALES:
            for timing in TIMINGS:
                label = f"{rng}_{scale}_{timing}"
                curve = best_so_far(load(label))
                ax.plot(curve.index, curve.values, color=style.SLOTS[i],
                        linestyle="-" if scale == "scaleson" else "--",
                        alpha=0.85, linewidth=1.3)
    ax.set_yscale("log")
    ax.set_xlabel("Generation")
    ax.set_ylabel("Best fitness so far")
    # Two-part legend: colour = range preset, linestyle = scale mode.
    from matplotlib.lines import Line2D
    range_handles = [Line2D([0], [0], color=style.SLOTS[i], label=RANGE_LABELS[r])
                     for i, r in enumerate(RANGES)]
    scale_handles = [Line2D([0], [0], color="0.3", linestyle="-", label="scales on"),
                     Line2D([0], [0], color="0.3", linestyle="--", label="scales off")]
    leg1 = ax.legend(handles=range_handles, loc="upper right", title="Range preset")
    ax.add_artist(leg1)
    ax.legend(handles=scale_handles, loc="upper right", bbox_to_anchor=(1.0, 0.72),
              title="Scale mode")
    return style.save(f, "C2_overlay")


if __name__ == "__main__":
    for p in plot_panels() + plot_overlay():
        print("wrote", p)
