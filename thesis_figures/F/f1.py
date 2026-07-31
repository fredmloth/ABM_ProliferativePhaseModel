"""F1 - initial-composition scenarios: myofibroblast count over time, 4 scenarios, each
viewable alone, as panels, and overlaid for comparison (user request: group related runs
in one figure but keep them separable, plus one direct-comparison overlay).

Uses the LOCKED parameter set at 4 composition-redistribution scenarios (3-seed each) from
ParallelRuns/verify_locked_runs.py's SCENARIOS. Scenarios hold the fib+myo pool (55%) and
M1+M2 pool (40%) fixed at the LATE composition preset (Appendix A5) and redistribute only
within each pair:
  late (base): pct_fib=35,   pct_myo=20               pct_M1=15,   pct_M2=25
  fib_high:    pct_fib=47.14, pct_myo=7.86             myo_high: pct_fib=7.86, pct_myo=47.14
  m1_high:     pct_M1=32.73,  pct_M2=7.27              m2_high:  pct_M1=7.27,  pct_M2=32.73

Run: /opt/anaconda3/bin/python thesis_figures/F/f1.py
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

import style

SCENARIO_DIR = style.REPO_ROOT / "Data" / "locked_runs"
SCENARIO_TAGS = ["fib_high", "myo_high", "m1_high", "m2_high"]
SCENARIO_LABELS = {
    "fib_high": "Fibroblast-high (fib47.14/myo7.86)",
    "myo_high": "Myofibroblast-high (fib7.86/myo47.14)",
    "m1_high": "M1-high (M1 32.73/M2 7.27)",
    "m2_high": "M2-high (M1 7.27/M2 32.73)",
}
SCENARIO_COLORS = dict(zip(SCENARIO_TAGS, style.SLOTS))
READOUT = "n_myofib"
N_SEEDS = 3

BIOLOGY_START_MCS = 3000
MCS_PER_DAY = 3200


def mcs_to_day(mcs):
    return 3.0 + (np.asarray(mcs, dtype=float) - BIOLOGY_START_MCS) / MCS_PER_DAY


def load_scenarios():
    return {tag: [pd.read_csv(SCENARIO_DIR / f"scenario_{tag}_s{s}" / "cell_counts.csv")
                  for s in range(1, N_SEEDS + 1)]
            for tag in SCENARIO_TAGS}


def draw_scenario(ax, tag, frames):
    day = mcs_to_day(frames[0]["mcs"].values)
    stack = np.vstack([f[READOUT].values.astype(float) for f in frames])
    mean, lo, hi = stack.mean(axis=0), stack.min(axis=0), stack.max(axis=0)
    ax.fill_between(day, lo, hi, color=SCENARIO_COLORS[tag], alpha=0.18, linewidth=0)
    ax.plot(day, mean, color=SCENARIO_COLORS[tag], linewidth=1.1)
    ax.set_xlabel("Post-burn day", fontsize=8)


def plot_singles(data):
    written = []
    for tag, df in data.items():
        f, ax = style.fig()
        draw_scenario(ax, tag, df)
        ax.set_ylabel("Myofibroblast count")
        written += style.save(f, f"F1_single_{tag}")
    return written


def plot_panels(data):
    style.apply()
    f, axes = plt.subplots(2, 2, figsize=(style.FULL * 1.1, style.FULL * 0.85))
    flat = [a for row in axes for a in row]
    for i, (ax, tag) in enumerate(zip(flat, SCENARIO_TAGS)):
        draw_scenario(ax, tag, data[tag])
        ax.set_title(SCENARIO_LABELS[tag], fontsize=8)
        if i % 2 == 0:
            ax.set_ylabel("Myofibroblast count", fontsize=8)
    f.tight_layout()
    return style.save(f, "F1_panels")


def plot_overlay(data):
    f, ax = style.fig()
    for tag in SCENARIO_TAGS:
        draw_scenario(ax, tag, data[tag])
    ax.set_ylabel("Myofibroblast count")
    handles = [Line2D([0], [0], color=SCENARIO_COLORS[t], label=SCENARIO_LABELS[t])
               for t in SCENARIO_TAGS]
    ax.legend(handles=handles, fontsize=7)
    return style.save(f, "F1_overlay")


if __name__ == "__main__":
    data = load_scenarios()
    written = plot_singles(data) + plot_panels(data) + plot_overlay(data)
    for p in written:
        print("wrote", p)
