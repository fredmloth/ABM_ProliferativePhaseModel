"""E4 - one combined figure, 2 rows (cell-type lattice, collagen I/III
ratio map) x 5 columns (post-burn day, DAYS below). Column headers name the day (top row
only); x/y voxel tick labels only on the bottom row / left column. Row 1 uses a SINGLE shared
legend (built from the union of cell types present across all selected days, so the same color
always means the same type) rather than a per-panel legend. Row 2 uses one shared colorbar.

Data: ParallelRuns/locked_lattice_results/lattice_day{...}.npz, 23 snapshots every 0.5 days
from day 3 to 14 (locked parameter set, late composition -
ParallelRuns/verify_locked_lattice.py) - DAYS below picks which ones to show.

Run: /opt/anaconda3/bin/python thesis_figures/E/e4_lattice_ratio_grid.py
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap, BoundaryNorm, LinearSegmentedColormap
from matplotlib.patches import Patch

import style

LATTICE_DIR = style.REPO_ROOT / "ParallelRuns" / "locked_lattice_results"

DAYS = [3.5, 4, 4.5, 6.5, 7.5, 9, 11, 14]

TYPEID_TO_KEY = {1: "n_fib", 2: "n_myofib", 3: "n_mono", 4: "n_RM",
                 5: "n_M1", 6: "n_M2", 8: "n_dead"}

RATIO_CMAP = LinearSegmentedColormap.from_list(
    "col1_col3_ratio", ["#1d4ed8", "#a21caf", "#b91c1c"], N=256)


def load_all():
    return {day: np.load(LATTICE_DIR / f"lattice_day{day:g}.npz") for day in DAYS}


def _typeid_image(d):
    cell_map = d["cell_map"]
    cell_types = d["cell_types"]
    typeid_image = np.zeros_like(cell_map, dtype=np.int32)
    occupied = cell_map > 0
    typeid_image[occupied] = cell_types[cell_map[occupied] - 1]
    return typeid_image


def _ratio(d):
    col1, col3 = d["col1_conc"], d["col3_conc"]
    total = col1 + col3
    floor = 1e-9 * max(total.max(), 1.0)
    return np.divide(col1, total, out=np.full_like(total, np.nan), where=total > floor)


def plot(data):
    """Split DAYS into 2 groups of up to 4 (too many columns in one row otherwise), stacked
    as 4 row-blocks: [cell-type group1, ratio group1, cell-type group2, ratio group2]."""
    style.apply()
    groups = [DAYS[:4], DAYS[4:]]
    n_cols = max(len(g) for g in groups)
    panel = style.FULL / 4
    f, axes = plt.subplots(4, n_cols, figsize=(panel * n_cols * 1.15, panel * 4 * 1.3),
                           constrained_layout=True)

    
    typeid_images = {day: _typeid_image(data[day]) for day in DAYS}
    present_types = sorted(set().union(*[set(np.unique(img)) - {0} for img in typeid_images.values()]))
    colors = ["#f5f5f0"] + [style.CELL_COLORS[TYPEID_TO_KEY[t]] for t in present_types]
    cmap = ListedColormap(colors)
    norm = BoundaryNorm([-.5] + [t + .5 for t in [0] + present_types], cmap.N)

    ratio_ims = []
    for g, days in enumerate(groups):
        cell_row, ratio_row = 2 * g, 2 * g + 1
        for c in range(n_cols):
            if c >= len(days):
                axes[cell_row, c].axis("off")
                axes[ratio_row, c].axis("off")
                continue
            day = days[c]
            ax = axes[cell_row, c]
            ax.imshow(typeid_images[day].T, origin="lower", cmap=cmap, norm=norm,
                      interpolation="nearest")
            ax.set_xticks([])
            ax.set_yticks([])
            ax.set_title(f"Day {day:g}", fontsize=8)
            if c == 0:
                ax.set_ylabel("Cell type", fontsize=8)

            ax = axes[ratio_row, c]
            ratio = _ratio(data[day])
            im = ax.imshow(ratio.T, origin="lower", cmap=RATIO_CMAP, vmin=0, vmax=1,
                           interpolation="nearest")
            ratio_ims.append(im)
            ax.set_facecolor("#dddddd")
            ax.set_xticks([])
            ax.set_yticks([])
            if c == 0:
                ax.set_ylabel("Collagen I/III\nratio", fontsize=8)


    cbar = f.colorbar(ratio_ims[-1], ax=axes.ravel().tolist(), location="right", shrink=0.95,
                      pad=0.02, aspect=40)
    cbar.set_ticks([0, 0.5, 1])
    cbar.set_ticklabels(["III", "50/50", "I"])

    handles = [Patch(facecolor=style.CELL_COLORS[TYPEID_TO_KEY[t]],
                     label=style.CELL_LABELS[TYPEID_TO_KEY[t]]) for t in present_types]
    f.legend(handles=handles, fontsize=7, loc="outside upper center", ncol=len(present_types))

    return style.save(f, "E4_lattice_ratio_grid")


if __name__ == "__main__":
    data = load_all()
    for p in plot(data):
        print("wrote", p)
