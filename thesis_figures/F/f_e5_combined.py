"""Combined figure: E5 (myofibroblast count by spatial zone, linear
overlay) as panel A + F1's overlay (myofibroblast count by initial-composition scenario) as
panel B, side by side (A wider, 2x2 internal grid; B narrower, single panel). Rendered as ONE
image sized to the thesis's full \\textwidth, rather than two separately-sized images placed in
LaTeX subfigures and rescaled - scaling an already-full-width 4-panel image down to ~0.59
\\textwidth (the user's first attempt) roughly halves its effective font size. Here every panel
renders at the same absolute font size as every other thesis figure, because the WHOLE combined
image - not each sub-image - is sized to \\textwidth.

Data: same two sources as e5.py (ParallelRuns/locked_runs_results/ensemble_s1..8) and f1.py
(.../scenario_{fib,myo,m1,m2}_high_s1..3).

Run: /opt/anaconda3/bin/python thesis_figures/F/f_e5_combined.py
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D

import style
import e5
import f1


SHORT_LABELS = {
    "fib_high": "Fibroblast-high",
    "myo_high": "Myofibroblast-high",
    "m1_high": "M1-high",
    "m2_high": "M2-high",
}


def plot(e5_df, f1_data):
    style.apply()
    f = plt.figure(figsize=(style.FULL, style.FULL * 0.66))
    outer = GridSpec(1, 2, figure=f, width_ratios=[0.56, 0.44], wspace=0.5)
    left = outer[0].subgridspec(2, 2, wspace=0.4, hspace=0.9)

    zone_axes = [f.add_subplot(left[i // 2, i % 2]) for i in range(4)]
    for i, (ax, key) in enumerate(zip(zone_axes[:3], e5.ZONE_KEYS)):
        e5.draw_zone(ax, key, e5_df)
        ax.set_title(e5.ZONE_LABELS[key], fontsize=9)
        if i >= 2:  # bottom row only
            ax.set_xlabel("Post-burn day", fontsize=8)
        if i == 0:
            ax.set_ylabel("Myofibroblast count", fontsize=8)
    ax_overlay = zone_axes[3]
    for key in e5.ZONE_KEYS:
        e5.draw_zone(ax_overlay, key, e5_df, log=False)
    ax_overlay.set_title("All zones (linear scale)", fontsize=9)
    ax_overlay.set_xlabel("Post-burn day", fontsize=8)

    ax_f1 = f.add_subplot(outer[1])
    for tag in f1.SCENARIO_TAGS:
        f1.draw_scenario(ax_f1, tag, f1_data[tag])
    ax_f1.set_ylabel("Myofibroblast count", fontsize=8, labelpad=2)
    ax_f1.set_xlabel("Post-burn day", fontsize=8)
    handles = [Line2D([0], [0], color=f1.SCENARIO_COLORS[t], label=SHORT_LABELS[t])
               for t in f1.SCENARIO_TAGS]

    ax_f1.legend(handles=handles, fontsize=7, loc="upper center",
                 bbox_to_anchor=(0.5, -0.22), ncol=2, frameon=False)

    zone_axes[0].text(-0.35, 1.35, "A", transform=zone_axes[0].transAxes,
                      fontsize=13, fontweight="bold", va="top")
    ax_f1.text(-0.22, 1.12, "B", transform=ax_f1.transAxes,
               fontsize=13, fontweight="bold", va="top")

    return style.save(f, "F_E5_combined")


if __name__ == "__main__":
    e5_df = e5.load_regions()
    f1_data = f1.load_scenarios()
    for p in plot(e5_df, f1_data):
        print("wrote", p)
