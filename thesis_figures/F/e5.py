"""E5 - myofibroblast counts by spatial zone (marginal/middle/outside) over the run - the
spatial-takeover diagnostic. Same combined-panel treatment as E1/E2: own y-axis per zone,
log overlay filling the 4th slot, no markers, thin line.

Uses the LOCKED parameter set at the LATE composition preset - 8-seed ensemble from
ParallelRuns/verify_locked_runs.py (see e1.py's module docstring).

Also imported directly by f_e5_combined.py (ZONE_KEYS, draw_zone, load_regions) for its
panel A, so this file is kept alongside it in thesis_figures/F/ even though its own
standalone outputs (E5_combined, E5_combined_linear) aren't separately requested.

Run: /opt/anaconda3/bin/python thesis_figures/F/e5.py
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

ZONE_KEYS = ["myofib_marginal", "myofib_middle", "myofib_outside"]
ZONE_LABELS = {"myofib_marginal": "Marginal", "myofib_middle": "Middle",
               "myofib_outside": "Outside"}
ZONE_COLORS = dict(zip(ZONE_KEYS, style.SLOTS))


def mcs_to_day(mcs):
    return 3.0 + (np.asarray(mcs, dtype=float) - BIOLOGY_START_MCS) / MCS_PER_DAY


def load_regions():
    """8-seed mean, matching E1's treatment of the same locked candidate."""
    frames = [pd.read_csv(RUNS_DIR / f"ensemble_s{s}" / "myofib_regions.csv")
              for s in range(1, 9)]
    out = {"mcs": frames[0]["mcs"].values}
    for key in ZONE_KEYS:
        stack = np.vstack([f[key].values.astype(float) for f in frames])
        out[key] = stack.mean(axis=0)
    return pd.DataFrame(out)


def draw_zone(ax, key, df, *, log=False):
    day = mcs_to_day(df["mcs"].values)
    y = df[key].values.astype(float)
    if log:
        y = np.maximum(y, 0.5)
    ax.plot(day, y, color=ZONE_COLORS[key], linewidth=1.1)


def plot_combined(df):
    style.apply()
    f, axes = plt.subplots(2, 2, figsize=(style.FULL * 1.15, style.FULL * 0.85))
    flat = [a for row in axes for a in row]

    for i, (ax, key) in enumerate(zip(flat, ZONE_KEYS)):
        draw_zone(ax, key, df)
        ax.set_title(ZONE_LABELS[key], fontsize=9)
        ax.set_xlabel("Post-burn day", fontsize=8)
        if i % 2 == 0:
            ax.set_ylabel("Myofibroblast count", fontsize=8)

    ax_overlay = flat[-1]
    for key in ZONE_KEYS:
        draw_zone(ax_overlay, key, df, log=True)
    ax_overlay.set_yscale("log")
    ax_overlay.set_title("All zones (log scale)", fontsize=9)
    ax_overlay.set_xlabel("Post-burn day", fontsize=8)

    f.tight_layout()
    return style.save(f, "E5_combined")


def plot_combined_linear(df):
    """Same layout, but the 4th panel overlays all zones on a LINEAR shared axis instead
    of log - trades away visibility of the early near-zero dynamics for a scale that
    matches the three panels above it."""
    style.apply()
    f, axes = plt.subplots(2, 2, figsize=(style.FULL * 1.15, style.FULL * 0.85))
    flat = [a for row in axes for a in row]

    for i, (ax, key) in enumerate(zip(flat, ZONE_KEYS)):
        draw_zone(ax, key, df)
        ax.set_title(ZONE_LABELS[key], fontsize=9)
        ax.set_xlabel("Post-burn day", fontsize=8)
        if i % 2 == 0:
            ax.set_ylabel("Myofibroblast count", fontsize=8)

    ax_overlay = flat[-1]
    for key in ZONE_KEYS:
        draw_zone(ax_overlay, key, df, log=False)
    ax_overlay.set_title("All zones (linear scale)", fontsize=9)
    ax_overlay.set_xlabel("Post-burn day", fontsize=8)

    f.tight_layout()
    return style.save(f, "E5_combined_linear")


if __name__ == "__main__":
    df = load_regions()
    for p in plot_combined(df) + plot_combined_linear(df):
        print("wrote", p)
