"""Shared look for every thesis figure. Change it here, every figure follows.

Sizing and font are locked to the thesis class file (book/a4paper/11pt,
\\setmarginsrb left 1.5in right 1.0in -> \\textwidth = 5.768in). Figures are
included at \\textwidth unscaled, so matplotlib points map 1:1 to document points.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO_ROOT = Path(__file__).resolve().parent.parent
OUT_DIR = REPO_ROOT / "Results" / "thesis_figures"

FULL = 5.768
HALF = 2.81
GOLDEN = 1.618


SLOTS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#4a3aa7"]
MARKERS = ["o", "s", "^", "D", "v", "P", "X"]

CELL_KEYS = ["n_fib", "n_myofib", "n_mono", "n_RM", "n_M1", "n_M2", "n_dead"]
CELL_LABELS = {"n_fib": "Fibroblast", "n_myofib": "Myofibroblast", "n_mono": "Monocyte",
               "n_RM": "Resting macrophage", "n_M1": "M1", "n_M2": "M2", "n_dead": "Dead"}
CELL_COLORS = dict(zip(CELL_KEYS,
    ["#15803d", "#1d4ed8", "#b91c1c", "#808000", "#6d28d9", "#be185d", "#0891b2"]))
CELL_MARKERS = dict(zip(CELL_KEYS, MARKERS))

FIELD_KEYS = ["PI", "AI", "PDGF", "MMP", "DAMPS"]
FIELD_LABELS = {"PI": "PI", "AI": "AI", "PDGF": "PDGF", "MMP": "MMP", "DAMPS": "DAMPs"}
FIELD_COLORS = dict(zip(FIELD_KEYS, SLOTS))
FIELD_MARKERS = dict(zip(FIELD_KEYS, MARKERS))


def apply():
    """cmr10 is matplotlib's bundled Computer Modern - the thesis body face - so
    figures match the document without a LaTeX install. Its glyph coverage is thin:
    put all non-ASCII in labels through mathtext ($\\mu$m, voxel$^2$)."""
    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": ["cmr10", "DejaVu Serif"],
        "mathtext.fontset": "cm",
        "axes.unicode_minus": False,
        "axes.formatter.use_mathtext": True,
        "font.size": 9,
        "axes.labelsize": 10,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "legend.fontsize": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.color": "0.9",
        "grid.linewidth": 0.6,
        "axes.axisbelow": True,
        "lines.linewidth": 2.0,
        "legend.frameon": False,
    })


def fig(width=FULL, height=None):
    apply()
    return plt.subplots(figsize=(width, height or width / GOLDEN))


def save(f, name):
    """Vector PDF for LaTeX, PNG for quick viewing. No ax.set_title() anywhere -
    the thesis class supplies titles via \\caption{}."""
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out = []
    for suffix in (".pdf", ".png"):
        p = OUT_DIR / f"{name}{suffix}"
        f.savefig(p, bbox_inches="tight", dpi=200)
        out.append(p)
    plt.close(f)
    return out
