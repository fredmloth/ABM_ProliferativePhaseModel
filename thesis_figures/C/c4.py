"""C4 - locked calibration candidate against the Chen/Lateef target data.

Observables follow objective.py's fitness_from() exactly (mac = n_RM+n_M1+n_M2; both
myofibroblast regions divided by the model's own marginal peak), so the figure shows what
CMA-ES actually optimized.

Uses the LOCKED parameter set, NOT the best-by-fitness cell. rangeoff_scalesoff_late has
better fitness (1.708 vs 2.707) but its fibroblast count climbs unbounded through day 15
with no plateau; rangebase_scalesoff_late was chosen instead for a biologically
plausible fibroblast trajectory, at the cost of a worse fit here.

Run: /opt/anaconda3/bin/python thesis_figures/C/c4.py
"""
import re
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import numpy as np
import pandas as pd

import style

CALIB_DIR = style.REPO_ROOT / "Data" / "calibration_matrix"
BEST_PER_CELL = CALIB_DIR / "best_per_cell.csv"
TIMESERIES_DIR = CALIB_DIR / "calib_matrix_timeseries"

sys.path.insert(0, str(style.REPO_ROOT / "ParallelRuns" / "calibration"))
import config as C  # noqa: E402
import targets as T  # noqa: E402


def mcs_to_day(mcs):
    """Same mapping as objective.py's _mcs_to_day, imported from config so the figure and
    the objective can never disagree."""
    return 3.0 + (np.asarray(mcs, dtype=float) - C.BIOLOGY_START_MCS) / C.MCS_PER_DAY


LOCKED_LABEL = "rangebase_scalesoff_late"


def locked_cell_label():
    df = pd.read_csv(BEST_PER_CELL)
    row = df[df["label"] == LOCKED_LABEL].iloc[0]
    return row["label"], row["fitness"]


def load_seeds(label):
    d = TIMESERIES_DIR / label
    out = []
    for counts_path in sorted(d.glob("*_cell_counts.csv")):
        stem = counts_path.name.replace("_cell_counts.csv", "")
        counts = pd.read_csv(counts_path)
        regions = pd.read_csv(d / f"{stem}_myofib_regions.csv")
        out.append({
            "seed": re.search(r"_s(\d+)$", stem).group(1),
            "day": mcs_to_day(counts["mcs"].values),
            "mac": (counts["n_RM"] + counts["n_M1"] + counts["n_M2"]).values.astype(float),
            "rday": mcs_to_day(regions["mcs"].values),
            "marg": regions["myofib_marginal"].values.astype(float),
            "mid": regions["myofib_middle"].values.astype(float),
        })
    return out


def plot_macrophage(seeds):
    f, ax = style.fig()
    for i, s in enumerate(seeds):
        peak = np.interp(T.MAC_DAYS, s["day"], s["mac"]).max()
        ax.plot(s["day"], s["mac"] / peak, color=style.SLOTS[0], alpha=0.75,
                linewidth=1.3, label="Model (3 seeds)" if i == 0 else None)
    ax.errorbar(T.MAC_DAYS, T.MAC_NORM, yerr=T.MAC_SEM_NORM, fmt=style.MARKERS[1],
                color=style.SLOTS[1], capsize=3, linestyle="none", markersize=6,
                label="Lateef (F4/80$^+$/mm$^2$)")
    ax.set_xlabel("Post-burn day")
    ax.set_ylabel("Total macrophage (peak-normalised)")
    ax.set_xlim(2, 16)
    ax.legend()
    return style.save(f, "C4_macrophage")


def plot_myofibroblast(seeds):
    f, ax = style.fig()
    for i, s in enumerate(seeds):
        peak = np.interp(T.MYO_DAYS, s["rday"], s["marg"]).max()
        ax.plot(s["rday"], s["marg"] / peak, color=style.SLOTS[0], alpha=0.75,
                linewidth=1.3, label="Model, marginal" if i == 0 else None)
        ax.plot(s["rday"], s["mid"] / peak, color=style.SLOTS[2], alpha=0.75,
                linewidth=1.3, label="Model, middle" if i == 0 else None)
    ax.errorbar(T.MYO_DAYS, T.MYO_MARG_NORM, yerr=T.MYO_MARG_SEM_NORM,
                fmt=style.MARKERS[1], color=style.SLOTS[1], capsize=3,
                linestyle="none", markersize=6, label=r"Chen, marginal ($\alpha$-SMA$^+$)")
    ax.errorbar(T.MYO_DAYS, T.MYO_MID_NORM, yerr=T.MYO_MID_SEM_NORM,
                fmt=style.MARKERS[3], color=style.SLOTS[3], capsize=3,
                linestyle="none", markersize=6, label="Chen, middle")
    ax.set_xlabel("Post-burn day")
    ax.set_ylabel(r"Myofibroblast ($\div$ marginal peak)")
    ax.set_xlim(2, 16)
    ax.legend()
    return style.save(f, "C4_myofibroblast")


if __name__ == "__main__":
    label, fitness = locked_cell_label()
    seeds = load_seeds(label)
    print(f"locked cell: {label}  (fitness {fitness:.3f}, {len(seeds)} seeds)")
    for p in plot_macrophage(seeds) + plot_myofibroblast(seeds):
        print("wrote", p)
