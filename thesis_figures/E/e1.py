"""E1 - cell counts over the 14-day run, all 7 types, 3-seed mean + range band.

One combined figure: 7 panels (one per type, own y-axis - magnitudes span ~35x, so a
shared axis would make the small populations invisible) in a 4x2 grid, with the log-scale
overlay filling the empty 8th slot for a single at-a-glance comparison. No inline legend
on the overlay - the panel titles above already name each color, and they sit in the same
figure. Colors match CompuCell3D's own default cell-type colors (style.CELL_COLORS).

Uses the LOCKED parameter set - rangebase_scalesoff_late, gen7/cand4, at the LATE
composition preset - 8-seed ensemble from ParallelRuns/verify_locked_runs.py (fresh
annealing, shortened pre-biology timing, _biology_start_mcs=3000 - see that script's
module docstring).

Run: /opt/anaconda3/bin/python thesis_figures/E/e1.py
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
    return [pd.read_csv(RUNS_DIR / f"ensemble_s{s}" / "cell_counts.csv") for s in range(1, 9)]


def seed_band(frames, key):
    """Mean across seeds with a min/max band - 3 seeds is too few for a meaningful std."""
    day = mcs_to_day(frames[0]["mcs"].values)
    stack = np.vstack([f[key].values.astype(float) for f in frames])
    return day, stack.mean(axis=0), stack.min(axis=0), stack.max(axis=0)


def draw_band(ax, key, frames, *, log=False):
    """Mean line only - no per-point markers (clutters a smooth trajectory) - with the
    seed min/max band as the only other visual element."""
    day, mean, lo, hi = seed_band(frames, key)
    color = style.CELL_COLORS[key]
    lo_plot = np.maximum(lo, 0.5) if log else lo
    ax.fill_between(day, lo_plot, hi, color=color, alpha=0.18, linewidth=0)
    ax.plot(day, mean, color=color, linewidth=1.1)


def plot_combined(frames):
    style.apply()
    f, axes = plt.subplots(4, 2, figsize=(style.FULL * 1.15, style.FULL * 1.3))
    flat = [a for row in axes for a in row]

    for i, (ax, key) in enumerate(zip(flat, style.CELL_KEYS)):
        draw_band(ax, key, frames)
        ax.set_title(style.CELL_LABELS[key], fontsize=9)
        ax.set_xlabel("Post-burn day", fontsize=8)
        if i % 2 == 0:  # left column only
            ax.set_ylabel("Cell count", fontsize=8)

    ax_overlay = flat[-1]
    for key in style.CELL_KEYS:
        draw_band(ax_overlay, key, frames)
    ax_overlay.set_title("All types (linear scale)", fontsize=9)
    ax_overlay.set_xlabel("Post-burn day", fontsize=8)

    f.tight_layout()
    return style.save(f, "E1_combined")


if __name__ == "__main__":
    frames = load_seeds()
    for p in plot_combined(frames):
        print("wrote", p)
