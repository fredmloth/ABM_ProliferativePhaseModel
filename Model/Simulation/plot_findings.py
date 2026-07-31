"""Result-plot generator: one script, one function per finding.
Separate from plot_results.py, which plots per-run biological diagnostics from
Results/runs/<timestamp>/ — this file is for cross-run / investigation-level plots
(e.g. performance sweeps) that don't belong to any single simulation run.

To add a new finding: write a new plot_<finding>() function in its own section
below, then call it from main(). Each function should be independently callable
(pass it a DataFrame, get back the path it wrote).

Usage: python Model/Simulation/plot_findings.py
Writes PNGs under Results/<finding_name>/.
"""
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

REPO_ROOT = Path(__file__).parent.parent.parent
RESULTS_DIR = REPO_ROOT / "Results"


def _save(fig, output_dir, filename):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    out_path = output_dir / filename
    fig.savefig(out_path, dpi=150)
    plt.close(fig)
    return out_path



WORKNODE_CSV = REPO_ROOT / "docs" / "worknode_grid_scaling.csv"
WORKNODE_OUTPUT_DIR = RESULTS_DIR / "worknode_scaling"


WORKNODE_GRID_COLORS = {100: "#0072B2", 200: "#E69F00", 400: "#009E73", 500: "#D55E00"}
WORKNODE_GRID_MARKERS = {100: "o", 200: "s", 400: "^", 500: "D"}

# Start of the final equal-reps sweep; earlier CSV rows are exploratory/debugging runs
# that would distort a mean+std plot.
WORKNODE_FINAL_SWEEP_START = "2026-07-14T00:24:26"


def load_worknode_scaling_csv(csv_path=WORKNODE_CSV, mode="annealing_loaded", min_timestamp=None):
    """Load the scaling CSV, keeping only rows for `mode` (the real timing runs;
    'annealing_only' rows are one-time snapshot-generation cost, not core scaling).

    Pass min_timestamp (e.g. WORKNODE_FINAL_SWEEP_START) to isolate one clean,
    equal-reps sweep and exclude earlier exploratory/debugging runs. Left as None
    by default so a fresh append-only sweep is picked up automatically.
    """
    df = pd.read_csv(csv_path)
    df = df[df["mode"] == mode]
    if min_timestamp is not None:
        df = df[df["timestamp"] >= min_timestamp]
    return df


def plot_worknode_rate_vs_processors(df, output_dir=WORKNODE_OUTPUT_DIR):
    """Line plot of s/MCS (lower = faster) vs. processor count, one line per grid
    size. Point = mean across repeats at that (grid, processor) combo; error bars
    show +/- 1 std where more than one repeat is present."""
    grouped = (df.groupby(["grid_dim", "processors"])["rate_s_per_mcs"]
                 .agg(["mean", "std", "size"]).reset_index())

    fig, ax = plt.subplots(figsize=(8, 5))
    for grid_dim in sorted(grouped["grid_dim"].unique()):
        sub = grouped[grouped["grid_dim"] == grid_dim].sort_values("processors")
        yerr = sub["std"].fillna(0)
        ax.errorbar(sub["processors"], sub["mean"], yerr=yerr,
                    label=f"{grid_dim}x{grid_dim}",
                    color=WORKNODE_GRID_COLORS.get(grid_dim, "#000000"),
                    marker=WORKNODE_GRID_MARKERS.get(grid_dim, "o"),
                    markersize=8, linewidth=2, capsize=4)

    ax.set_xlabel("Processors (NumberOfProcessors)")
    ax.set_ylabel("s / MCS (lower is better)")
    ax.set_title("Runtime per MCS vs. processor count, by grid size")
    ax.grid(True, color="0.85", linewidth=0.8)
    ax.set_axisbelow(True)
    ax.legend(title="Grid size", fontsize=9, loc="upper left", bbox_to_anchor=(1.02, 1))
    fig.tight_layout()
    return _save(fig, output_dir, "rate_vs_processors.png")


# --- Finding: decay steady-state calibration sweep ---

DECAY_CSV = REPO_ROOT / "docs" / "decay_calibration_sweep.csv"
DECAY_OUTPUT_DIR = RESULTS_DIR / "decay_calibration"
DECAY_TARGET = 2e-5

# Same Okabe-Ito subset as the worknode plot, one color per field.
DECAY_FIELD_COLORS = {"PI": "#0072B2", "AI": "#E69F00", "PDGF": "#009E73", "MMP": "#D55E00"}
DECAY_FIELD_MARKERS = {"PI": "o", "AI": "s", "PDGF": "^", "MMP": "D"}


DECAY_FINAL_VALUES = {"PI": 0.0614, "AI": 0.0686, "PDGF": 0.070, "MMP": 0.070}


def load_decay_calibration_csv(csv_path=DECAY_CSV):
    """Load the stage-2 zoom sweep (all 4 fields, one shared decay range — see field_decisions.md).
    Each row is one (field, decay) point's plateaued field_max value from a frozen-cell, 24000-MCS,
    normalized-secretion run."""
    return pd.read_csv(csv_path)


def plot_decay_calibration(df, output_dir=DECAY_OUTPUT_DIR):
    """Log-log C_end vs decay, one line per field, with the target line and each field's final
    (interpolated, not extrapolated) calibrated decay marked."""
    fig, ax = plt.subplots(figsize=(7, 5.5))
    for field in ["PI", "AI", "PDGF", "MMP"]:
        sub = df[df["field"] == field].sort_values("decay")
        ax.plot(sub["decay"], sub["C_end"], label=field,
                color=DECAY_FIELD_COLORS[field], marker=DECAY_FIELD_MARKERS[field],
                markersize=7, linewidth=2)
        ax.axvline(DECAY_FINAL_VALUES[field], color=DECAY_FIELD_COLORS[field],
                   linestyle=":", linewidth=1, alpha=0.6)

    ax.axhline(DECAY_TARGET, color="0.3", linestyle="--", linewidth=1.5, label="target C*=2e-5")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("decay (/MCS)")
    ax.set_ylabel("plateaued field_max (C_end)")
    ax.set_title("Decay steady-state calibration — stage-2 zoom sweep (200², 24000 MCS)")
    ax.grid(True, which="both", color="0.9", linewidth=0.6)
    ax.set_axisbelow(True)
    ax.legend(fontsize=9, loc="upper right")
    fig.tight_layout()
    return _save(fig, output_dir, "decay_calibration_sweep.png")


def main():
    """Run every finding's loader + plot function and print the written paths."""
    df = load_worknode_scaling_csv(min_timestamp=WORKNODE_FINAL_SWEEP_START)
    out_path = plot_worknode_rate_vs_processors(df)
    print(f"Wrote {out_path}")

    out_path = plot_decay_calibration(load_decay_calibration_csv())
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
