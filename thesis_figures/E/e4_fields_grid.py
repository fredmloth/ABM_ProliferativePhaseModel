"""E4 - one combined figure, field concentration heatmaps, 7 rows (PI, AI,
PDGF, MMP, DAMPs, collagen I, collagen III) x 5 columns (post-burn day 3.2, 4.5, 7, 10, 14).
Column headers name the day (once, top row only); row labels name the field (once, left column
only); x/y voxel tick labels only on the bottom row / left column respectively, since every
panel shares the same domain. Color scale is shared PER ROW (one colorbar per row, on the
right) rather than per-panel, so intensity changes across days are visually comparable within a
field - a per-panel auto-scale would hide exactly the temporal trend these 5 timepoints exist to
show.

Data: ParallelRuns/locked_lattice_results/lattice_day{...}.npz, 23 snapshots every 0.5 days
from day 3 to 14 (locked parameter set, late composition -
ParallelRuns/verify_locked_lattice.py) - DAYS below picks which ones to show; adjust freely,
every day in the pool is on disk.

Run: /opt/anaconda3/bin/python thesis_figures/E/e4_fields_grid.py
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import matplotlib.pyplot as plt
import numpy as np

import style

LATTICE_DIR = style.REPO_ROOT / "ParallelRuns" / "locked_lattice_results"

DAYS = [3.5, 4, 4.5, 6.5, 7.5, 9, 11, 14]

ROW_KEYS = ["PI", "AI", "PDGF", "MMP", "DAMPS", "col1_conc", "col3_conc"]
ROW_LABELS = {**style.FIELD_LABELS, "col1_conc": "Collagen I", "col3_conc": "Collagen III"}


VMAX_OVERRIDE = {
    "PI": None,
}

RESCALE = {
    ("PI", 3.5): 10,
}


def load_all():
    return {day: np.load(LATTICE_DIR / f"lattice_day{day:g}.npz") for day in DAYS}


def plot(data):
    style.apply()
    n_rows, n_cols = len(ROW_KEYS), len(DAYS)
    panel = style.FULL / 5
    f, axes = plt.subplots(n_rows, n_cols,
                            figsize=(panel * n_cols * 1.05, panel * n_rows * 0.95))

    for r, key in enumerate(ROW_KEYS):
        scaled = {day: data[day][key] / RESCALE.get((key, day), 1) for day in DAYS}
        per_day_max = {day: float(scaled[day].max()) for day in DAYS}
        print(f"{key}: per-day max (after rescale) = {per_day_max}")
        override = VMAX_OVERRIDE.get(key)
        row_max = override if override is not None else max(per_day_max.values())
        vmax = row_max if row_max > 0 else 1.0
        ims = []
        for c, day in enumerate(DAYS):
            ax = axes[r, c]
            arr = scaled[day]
            im = ax.imshow(arr.T, origin="lower", cmap="Blues", vmin=0, vmax=vmax,
                            interpolation="nearest")
            ims.append(im)
            ax.set_xticks([])
            ax.set_yticks([])
            if r == 0:
                factor = RESCALE.get((key, day))
                title = f"Day {day:g}" + (f" ($\\times${factor})" if factor else "")
                ax.set_title(title, fontsize=8)
            if c == 0:
                ax.set_ylabel(ROW_LABELS[key], fontsize=8)

        cax = f.colorbar(ims[-1], ax=axes[r, :].tolist(), shrink=0.85, pad=0.02, aspect=15)
        cax.ax.tick_params(labelsize=6)

    return style.save(f, "E4_fields_grid")


if __name__ == "__main__":
    data = load_all()
    for p in plot(data):
        print("wrote", p)
