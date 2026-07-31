"""C2 (single-run variant) - CMA-ES convergence for the first real calibration run
(Results/Calibration/, 2026-07-25), one free-parameter set, 22 generations, 9
candidates/gen x 3 seeds. Chosen over the 18-cell matrix (c2.py) to show CMA-ES
actually converging - the matrix cells only ran 8 generations each.

Run: /opt/anaconda3/bin/python thesis_figures/C/c2_single.py
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import pandas as pd

import style

RUN_DIR = style.REPO_ROOT / "Data" / "calibration_single"
PENALTY = 1_000_000.0


def load():
    df = pd.read_csv(RUN_DIR / "ensemble.csv")
    return df[df["fitness"] < PENALTY]


def best_so_far(df):
    return df.groupby("gen")["fitness"].min().sort_index().cummin()


def plot_convergence(df):
    """Best-so-far fitness, plus every evaluated candidate as faint points to show
    the population spread CMA-ES is searching each generation."""
    f, ax = style.fig()
    ax.scatter(df["gen"], df["fitness"], s=10, alpha=0.25, color=style.SLOTS[0],
               edgecolors="none", label="Evaluated candidates")
    curve = best_so_far(df)
    ax.plot(curve.index, curve.values, color=style.SLOTS[1], marker=style.MARKERS[1],
            markersize=5, linewidth=2, label="Best so far")
    ax.set_yscale("log")
    ax.set_xlabel("Generation")
    ax.set_ylabel("Fitness")
    ax.legend()
    return style.save(f, "C2_single_convergence")


if __name__ == "__main__":
    df = load()
    n_penalty = pd.read_csv(RUN_DIR / "ensemble.csv").shape[0] - len(df)
    print(f"{len(df)} candidates, {df['gen'].nunique()} generations, "
          f"{n_penalty} penalty rows excluded")
    for p in plot_convergence(df):
        print("wrote", p)
