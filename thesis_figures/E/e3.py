"""E3 - collagen I vs III over time: the scar-type readout (RQ3).

Uses the LOCKED parameter set at the LATE composition preset - 8-seed ensemble from
ParallelRuns/verify_locked_runs.py (see e1.py's module docstring).
day = 3.0 + (mcs - 3000)/3200 (this batch's own timing - see verify_locked_runs.py).

Run: /opt/anaconda3/bin/python thesis_figures/E/e3.py
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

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


def plot_levels(frames):
    """Collagen I and III mean field concentration, each seed a thin line."""
    f, ax = style.fig()
    for i, df in enumerate(frames):
        day = mcs_to_day(df["mcs"].values)
        ax.plot(day, df["col1"], color=style.SLOTS[0], alpha=0.75, linewidth=1.3,
               label="Collagen I" if i == 0 else None)
        ax.plot(day, df["col3"], color=style.SLOTS[2], alpha=0.75, linewidth=1.3,
               label="Collagen III" if i == 0 else None)
    ax.set_xlabel("Post-burn day")
    ax.set_ylabel("Mean field concentration")
    ax.legend()
    return style.save(f, "E3_collagen_levels")


def plot_ratio(frames):
    """Collagen I / III - the scar-type signal itself, not just the two levels."""
    f, ax = style.fig()
    for i, df in enumerate(frames):
        day = mcs_to_day(df["mcs"].values)
        ratio = df["col1"] / df["col3"].replace(0, np.nan)
        ax.plot(day, ratio, color=style.SLOTS[0], alpha=0.8, linewidth=1.3,
               label="Model (8 seeds)" if i == 0 else None)
    ax.set_xlabel("Post-burn day")
    ax.set_ylabel("Collagen I / III ratio")
    ax.legend()
    return style.save(f, "E3_collagen_ratio")


if __name__ == "__main__":
    frames = load_seeds()
    for df in frames:
        print(f"end-of-run I/III ratio: {df['col1'].iloc[-1] / df['col3'].iloc[-1]:.2f}")
    for p in plot_levels(frames) + plot_ratio(frames):
        print("wrote", p)
