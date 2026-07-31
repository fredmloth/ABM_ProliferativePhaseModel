"""Morris sensitivity plots: mu* heatmap and mu*/sigma scatter, one per output metric.

Consumes morris_indices_<screen>.csv from analyze.py. matplotlib.use("Agg") before importing
pyplot so this runs headless on a Snellius compute node (same setup as plot_findings.py).
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from . import ilr, metrics

# dataviz skill palette (references/palette.md): sequential magnitude uses one hue, light->dark.
SEQUENTIAL_CMAP = "Blues"
# Single-series marker/text colors: slot-1 blue for the mark, muted ink for labels (text never
# wears the data color, per dataviz skill references/marks-and-anatomy.md).
MARKER_COLOR = "#2a78d6"
LABEL_COLOR = "#52514e"


def _save(fig, output_dir, filename):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    out_path = output_dir / filename
    fig.savefig(out_path, dpi=150)
    plt.close(fig)
    return out_path


def heatmap(indices_csv, out_dir, screen):
    """Per-output-normalised mu* heatmap, one row per parameter, one column per output metric."""
    df = pd.read_csv(indices_csv)
    pivot = df.pivot(index="name", columns="output", values="mu_star")
    pivot = pivot[[y for y in metrics.Y_COLUMNS if y in pivot.columns]]
    # Normalise per output column: outputs are on very different scales (counts, ratios,
    # rates), so a shared raw color scale would let one metric swamp the others.
    normed = pivot.div(pivot.max(axis=0), axis=1)

    fig, ax = plt.subplots(figsize=(1.1 * len(normed.columns) + 2, 0.4 * len(normed.index) + 2))
    im = ax.imshow(normed.to_numpy(), cmap=SEQUENTIAL_CMAP, vmin=0, vmax=1, aspect="auto")

    ax.set_xticks(range(len(normed.columns)))
    ax.set_xticklabels(normed.columns, rotation=45, ha="right")
    ax.set_yticks(range(len(normed.index)))
    ax.set_yticklabels(normed.index)

    # Annotate each cell; label color flips for contrast against the light/dark end of the ramp.
    for i in range(normed.shape[0]):
        for j in range(normed.shape[1]):
            val = normed.iat[i, j]
            text_color = "white" if val > 0.6 else "#0b0b0b"
            ax.text(j, i, f"{val:.2f}", ha="center", va="center", color=text_color, fontsize=7)

    cbar = fig.colorbar(im, ax=ax)
    cbar.set_label("normalised mu*")

    ax.set_title(f"Morris screen {screen}: mu* (normalised per output)")
    fig.tight_layout()

    if screen == "A":
        # ilr_0..ilr_4 are orthonormal composition contrasts (Aitchison ILR basis over
        # ilr.PARTS), not individual cell types — see ilr.py.
        fig.text(0.01, 0.01,
                  "ilr_0..ilr_4 are orthonormal composition contrasts over ilr.PARTS "
                  f"({', '.join(ilr.PARTS)}), not individual cell types.",
                  fontsize=7, color=LABEL_COLOR)
        fig.subplots_adjust(bottom=0.28)

    return str(_save(fig, out_dir, f"morris_heatmap_{screen}.png"))


def mu_star_sigma_scatter(indices_csv, out_dir, screen):
    """One mu*/sigma scatter plot per output metric, labeling each point by parameter name."""
    df = pd.read_csv(indices_csv)
    paths = []
    for y in metrics.Y_COLUMNS:
        sub = df[df["output"] == y]
        fig, ax = plt.subplots(figsize=(6, 5))
        ax.scatter(sub["mu_star"], sub["sigma"], s=64, color=MARKER_COLOR,
                   edgecolors="white", linewidths=1, zorder=3)
        for _, row in sub.iterrows():
            ax.annotate(row["name"], (row["mu_star"], row["sigma"]),
                        textcoords="offset points", xytext=(5, 4),
                        fontsize=7, color=LABEL_COLOR)
        ax.set_xlabel("mu* (mean absolute elementary effect)")
        ax.set_ylabel("sigma (std dev of elementary effects)")
        ax.set_title(f"Morris screen {screen}: {y}")
        ax.grid(True, linewidth=0.5, color="#e1e0d9")
        ax.set_axisbelow(True)
        fig.tight_layout()
        paths.append(str(_save(fig, out_dir, f"morris_scatter_{screen}_{y}.png")))
    return paths


def render_all(out_dir, screen):
    """Render the heatmap and all mu*/sigma scatter plots for one screen; return their paths."""
    out_dir = Path(out_dir)
    indices_csv = out_dir / f"morris_indices_{screen}.csv"
    paths = [heatmap(indices_csv, out_dir, screen)]
    paths.extend(mu_star_sigma_scatter(indices_csv, out_dir, screen))
    return paths
