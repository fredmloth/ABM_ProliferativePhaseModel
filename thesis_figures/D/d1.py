"""D1 - Morris mu* heatmap, all 14 Screen B parameters x 10 tracked outputs, run through the
thesis_figures style pipeline. Same underlying data and normalization as
ParallelRuns/morris/plots.py's heatmap() (per-output-column normalization, since outputs are on
very different scales - counts, ratios, rates), restyled to match every other thesis figure
(cmr10 font, thesis palette) instead of the raw Snellius-rendered PNG.

Data: ParallelRuns/_morris_out_B_locked/morris_indices_B.csv, Morris Screen B, r=15, anchored on
the locked parameter set (Appendix A2/A7).

Run: /opt/anaconda3/bin/python thesis_figures/D/d1.py
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import pandas as pd

import style

MORRIS_DIR = style.REPO_ROOT / "Data" / "morris_screenB_locked"

OUTPUT_ORDER = ["col1_level", "col1_rate", "col3_level", "col3_rate",
                "m1_m2_early", "m1_m2_late", "fib_myo_early", "fib_myo_late",
                "dead_count", "dead_removal_rate"]


OUTPUT_LABELS = {
    "col1_level": "Collagen I, day 11",
    "col1_rate": "Collagen I rate,\nday 7" + r"$\to$" + "11",
    "col3_level": "Collagen III, day 11",
    "col3_rate": "Collagen III rate,\nday 7" + r"$\to$" + "11",
    "m1_m2_early": "M1/M2 ratio, day 7",
    "m1_m2_late": "M1/M2 ratio, day 11",
    "fib_myo_early": "Fib/Myofib ratio,\nday 7",
    "fib_myo_late": "Fib/Myofib ratio,\nday 11",
    "dead_count": "Dead cell count,\nday 11",
    "dead_removal_rate": "Dead removal rate,\nday 7" + r"$\to$" + "11",
}

PARAM_LABELS = {
    "weight_m_to_m0": r"weight$_{m \to m0}$",
    "weight_m0_to_m1_PI": r"weight$_{m0 \to m1}^{PI}$",
    "weight_m0_to_m1_AI": r"weight$_{m0 \to m1}^{AI}$",
    "weight_m1_to_m2": r"weight$_{m1 \to m2}$",
    "weight_m1_to_m2_DAMPS": r"weight$_{m1 \to m2}^{DAMPS}$",
    "weight_f_to_mf": r"weight$_{f \to mf}$",
    "DAMPS_secretion": "DAMPS secretion",
    "k_max_col1": r"$k_{max}$, collagen I",
    "k_max_col3": r"$k_{max}$, collagen III",
    "fib_col1_frac": "Fibroblast collagen-I\nfraction",
    "myo_col1_frac": "Myofibroblast\ncollagen-I fraction",
    "MMP_scale": "MMP scale",
    "inh_DAMPS_ECM": "DAMPS ECM-inhibition\nthreshold",
    "monocyte_recruitment_count": "Monocyte recruitment\ncount",
}


def load_pivot():
    df = pd.read_csv(MORRIS_DIR / "morris_indices_B.csv")
    pivot = df.pivot(index="name", columns="output", values="mu_star")
    pivot = pivot[[c for c in OUTPUT_ORDER if c in pivot.columns]]

    return pivot.div(pivot.max(axis=0), axis=1)


def plot(normed):
    style.apply()
    f, ax = style.fig(width=style.FULL, height=style.FULL * 0.85)
    ax.grid(False)
    im = ax.imshow(normed.to_numpy(), cmap="Blues", vmin=0, vmax=1, aspect="auto")

    ax.set_xticks(range(len(normed.columns)))
    ax.set_xticklabels([OUTPUT_LABELS[c] for c in normed.columns],
                        rotation=45, ha="right", fontsize=7)
    ax.set_yticks(range(len(normed.index)))
    ax.set_yticklabels([PARAM_LABELS[n] for n in normed.index], fontsize=7)

    for i in range(normed.shape[0]):
        for j in range(normed.shape[1]):
            val = normed.iat[i, j]
            text_color = "white" if val > 0.6 else "#0b0b0b"
            ax.text(j, i, f"{val:.2f}", ha="center", va="center", color=text_color, fontsize=6)

    cbar = f.colorbar(im, ax=ax, shrink=0.85)
    cbar.set_label(r"normalized $\mu^*$ (per output column)")
    f.tight_layout()
    return style.save(f, "D1_morris_heatmap")


if __name__ == "__main__":
    normed = load_pivot()
    for p in plot(normed):
        print("wrote", p)
