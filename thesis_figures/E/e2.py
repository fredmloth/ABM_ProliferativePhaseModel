"""E2 - signal field means over the 14-day run, PI/AI/PDGF/MMP/DAMPs, 8-seed mean + range
band. Same combined-panel treatment as E1: 5 panels (own y-axis each - magnitudes span
~10,000x, PI ~1e-6 to DAMPs ~0.02) in a 3x2 grid, log-scale overlay in the empty 6th slot,
no markers, thin mean line, y-label on the left column only.

Uses the LOCKED parameter set at the LATE composition preset - 8-seed ensemble from
ParallelRuns/verify_locked_runs.py (see e1.py's module docstring for the same data source).

Run: /opt/anaconda3/bin/python thesis_figures/E/e2.py
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import style

RUNS_DIR = style.REPO_ROOT / "Data" / "locked_runs"
BIOLOGY_START_MCS = 3000
MCS_PER_DAY = 3200


def mcs_to_day(mcs):
    return 3.0 + (np.asarray(mcs, dtype=float) - BIOLOGY_START_MCS) / MCS_PER_DAY


def load_seeds():
    return [pd.read_csv(RUNS_DIR / f"ensemble_s{s}" / "field_means.csv") for s in range(1, 9)]


def seed_band(frames, key):
    day = mcs_to_day(frames[0]["mcs"].values)
    stack = np.vstack([f[key].values.astype(float) for f in frames])
    return day, stack.mean(axis=0), stack.min(axis=0), stack.max(axis=0)


LOG_FLOOR = 1e-8


def draw_band(ax, key, frames, *, log=False):
    day, mean, lo, hi = seed_band(frames, key)
    color = style.FIELD_COLORS[key]
    lo_plot = np.maximum(lo, LOG_FLOOR) if log else lo
    mean_plot = np.maximum(mean, LOG_FLOOR) if log else mean
    ax.fill_between(day, lo_plot, np.maximum(hi, LOG_FLOOR), color=color, alpha=0.18, linewidth=0)
    ax.plot(day, mean_plot, color=color, linewidth=1.1)


def plot_combined(frames):
    style.apply()
    f, axes = plt.subplots(3, 2, figsize=(style.FULL * 1.15, style.FULL * 1.0))
    flat = [a for row in axes for a in row]

    for i, (ax, key) in enumerate(zip(flat, style.FIELD_KEYS)):
        draw_band(ax, key, frames)
        ax.set_title(style.FIELD_LABELS[key], fontsize=9)
        ax.set_xlabel("Post-burn day", fontsize=8)
        if i % 2 == 0:
            ax.set_ylabel("Mean concentration", fontsize=8)

    ax_overlay = flat[-1]
    for key in style.FIELD_KEYS:
        draw_band(ax_overlay, key, frames)
    ax_overlay.set_title("All fields (linear scale)", fontsize=9)
    ax_overlay.set_xlabel("Post-burn day", fontsize=8)

    f.tight_layout()
    return style.save(f, "E2_combined")


if __name__ == "__main__":
    frames = load_seeds()
    for p in plot_combined(frames):
        print("wrote", p)
