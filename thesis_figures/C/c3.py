"""C3 - which of the 18 calibration matrix configurations won.

Sequential single-hue encoding (never a rainbow, never a categorical slot) since
fitness is a magnitude. Reversed so darker = lower fitness = better.

Run: /opt/anaconda3/bin/python thesis_figures/C/c3.py
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import matplotlib.colors as mcolors
import pandas as pd

import style

CALIB_DIR = style.REPO_ROOT / "Data" / "calibration_matrix"
BEST_PER_CELL = CALIB_DIR / "best_per_cell.csv"

RANGE_ORDER = ["rangeheavy", "rangeoff", "rangebase"]
RANGE_LABELS = {"rangeheavy": "heavy", "rangeoff": "off", "rangebase": "base"}
COL_ORDER = [(s, t) for s in ["on", "off"] for t in ["baseline", "early", "late"]]


def fitness_matrix():
    df = pd.read_csv(BEST_PER_CELL)
    df["col"] = list(zip(df["scale_mode"], df["comp_preset"]))
    m = df.pivot(index="range_preset", columns="col", values="fitness")
    return m.reindex(index=RANGE_ORDER, columns=COL_ORDER)


def plot():
    m = fitness_matrix()

    norm = mcolors.LogNorm(vmin=m.values.min(), vmax=m.values.max())
    f, ax = style.fig(height=style.FULL / 2.3)
    im = ax.imshow(m.values, cmap="Blues_r", aspect="auto", norm=norm)

    ax.set_xticks(range(m.shape[1]))
    ax.set_xticklabels([f"scale {s}\n{t}" for s, t in COL_ORDER], fontsize=7)
    ax.set_yticks(range(m.shape[0]))
    ax.set_yticklabels([RANGE_LABELS[r] for r in m.index], fontsize=9)
    ax.set_ylabel("Range preset")
    ax.grid(False)

    log_vmin, log_vmax = norm(m.values.min()), norm(m.values.max())
    for i in range(m.shape[0]):
        for j in range(m.shape[1]):
            v = m.values[i, j]
            textcolor = "white" if norm(v) < 0.45 else "0.1"
            ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=8, color=textcolor)

    f.colorbar(im, ax=ax, label="Best fitness (lower is better)", shrink=0.9)
    return style.save(f, "C3_matrix")


if __name__ == "__main__":
    m = fitness_matrix()
    print(m.round(2))
    for p in plot():
        print("wrote", p)
