"""Post-run diagnostic plot generator for burn wound ABM.
Usage: python Model/Simulation/plot_results.py Results/runs/<timestamp>/
Reads 4 CSV files written by PlotSteppable and writes 5 PNG files into same run directory.
"""
import sys
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path


def load(run_dir, filename):
    """Read one of PlotSteppable's CSVs from a run directory."""
    return pd.read_csv(run_dir / filename)


def plot_cell_counts(run_dir, df):
    """Plot cell type population counts over time."""
    fig, ax = plt.subplots(figsize=(10, 5))
    for col, label in [("n_fib", "Fibroblast"), ("n_myofib", "Myofibroblast"), ("n_mono", "Monocyte"),
                       ("n_RM", "RMacrophage"), ("n_M1", "Macrophage1"), ("n_M2", "Macrophage2"),
                       ("n_dead", "DeadCells")]:
        ax.plot(df["mcs"], df[col], label=label)
    ax.set_xlabel("MCS")
    ax.set_ylabel("Cell count")
    ax.set_title("Cell populations over time")
    ax.legend(loc="upper right", fontsize=8)
    fig.tight_layout()
    fig.savefig(run_dir / "cell_counts.png", dpi=150)
    plt.close(fig)


def plot_field_means(run_dir, df):
    """Plot each signal/collagen field's domain mean over time."""
    fig, ax = plt.subplots(figsize=(10, 5))
    for col in ("PI", "AI", "PDGF", "MMP", "DAMPS", "col1", "col3"):
        ax.plot(df["mcs"], df[col], label=col)
    ax.set_xlabel("MCS")
    ax.set_ylabel("Mean concentration")
    ax.set_title("Field means over time")
    ax.legend(loc="upper right", fontsize=8)
    fig.tight_layout()
    fig.savefig(run_dir / "field_means.png", dpi=150)
    plt.close(fig)


def plot_ecm_coverage(run_dir, df):
    """Plot the ECM-covered lattice fraction over time."""
    fig, ax = plt.subplots(figsize=(10, 4))
    ax.plot(df["mcs"], df["ecm_fraction"], color="saddlebrown")
    ax.set_xlabel("MCS")
    ax.set_ylabel("ECM fraction")
    ax.set_title("ECM coverage over time")
    ax.set_ylim(0, 1)
    fig.tight_layout()
    fig.savefig(run_dir / "ecm_coverage.png", dpi=150)
    plt.close(fig)


def plot_events_cumulative(run_dir, df):
    """Plot cumulative differentiation/death/mitosis event counts over time."""
    fig, ax = plt.subplots(figsize=(10, 5))
    diff_cols    = {"diff_mono_M0": "Mono→M0", "diff_M0_M1": "M0→M1",
                    "diff_M1_M2": "M1→M2", "diff_fib_myofib": "Fib→Myo"}
    death_cols   = {"deaths_fib": "Death Fib", "deaths_myofib": "Death Myo",
                    "deaths_mono": "Death Mono", "deaths_RM": "Death RM",
                    "deaths_M1": "Death M1", "deaths_M2": "Death M2",
                    "deaths_boundary": "Death Boundary"}
    mitosis_cols = {"mitoses_attempt_fib": "Mitosis Fib attempt", "mitoses_fail_fib": "Mitosis Fib fail",
                     "mitoses_fib": "Mitosis Fib success",
                     "mitoses_attempt_myofib": "Mitosis Myo attempt", "mitoses_fail_myofib": "Mitosis Myo fail",
                     "mitoses_myofib": "Mitosis Myo success"}
    for col, label in {**diff_cols, **death_cols, **mitosis_cols}.items():
        ax.plot(df["mcs"], df[col], label=label)
    ax.set_xlabel("MCS")
    ax.set_ylabel("Cumulative count")
    ax.set_title("Cumulative events over time")
    ax.legend(loc="upper left", fontsize=7, ncol=2)
    fig.tight_layout()
    fig.savefig(run_dir / "events_cumulative.png", dpi=150)
    plt.close(fig)


def plot_events_rates(run_dir, df):
    """Plot per-interval (diff of cumulative) differentiation/death/mitosis rates over time."""
    fig, axes = plt.subplots(3, 1, figsize=(10, 10), sharex=True)
    diff_cols  = ["diff_mono_M0", "diff_M0_M1", "diff_M1_M2", "diff_fib_myofib"]
    death_cols = ["deaths_fib", "deaths_myofib", "deaths_mono", "deaths_RM",
                  "deaths_M1", "deaths_M2", "deaths_boundary"]
    mito_cols  = ["mitoses_attempt_fib", "mitoses_fail_fib", "mitoses_fib",
                  "mitoses_attempt_myofib", "mitoses_fail_myofib", "mitoses_myofib"]
    labels = {
        "diff_mono_M0": "Mono→M0", "diff_M0_M1": "M0→M1",
        "diff_M1_M2": "M1→M2", "diff_fib_myofib": "Fib→Myo",
        "deaths_fib": "Fib", "deaths_myofib": "Myo", "deaths_mono": "Mono",
        "deaths_RM": "RM", "deaths_M1": "M1", "deaths_M2": "M2",
        "deaths_boundary": "Boundary",
        "mitoses_attempt_fib": "Fib attempt", "mitoses_fail_fib": "Fib fail", "mitoses_fib": "Fib success",
        "mitoses_attempt_myofib": "Myo attempt", "mitoses_fail_myofib": "Myo fail", "mitoses_myofib": "Myo success",
    }
    for ax, cols, title in zip(axes,
                                [diff_cols, death_cols, mito_cols],
                                ["Differentiation rate", "Death rate", "Mitosis rate"]):
        for col in cols:
            rate = df[col].diff().fillna(0)
            ax.plot(df["mcs"], rate, label=labels[col])
        ax.set_ylabel("Events / interval")
        ax.set_title(title)
        ax.legend(loc="upper right", fontsize=7)
    axes[-1].set_xlabel("MCS")
    fig.tight_layout()
    fig.savefig(run_dir / "events_rates.png", dpi=150)
    plt.close(fig)


def main():
    """CLI entry point: load a run's CSVs and write all 5 diagnostic PNGs."""
    if len(sys.argv) != 2:
        print("Usage: python plot_results.py <run_dir>")
        sys.exit(1)
    run_dir = Path(sys.argv[1])
    if not run_dir.exists():
        print(f"Directory not found: {run_dir}")
        sys.exit(1)
    print(f"Reading CSVs from {run_dir}")
    counts = load(run_dir, "cell_counts.csv")
    fields = load(run_dir, "field_means.csv")
    ecm    = load(run_dir, "ecm_coverage.csv")
    events = load(run_dir, "events_cumulative.csv")
    plot_cell_counts(run_dir, counts)
    print("  cell_counts.png")
    plot_field_means(run_dir, fields)
    print("  field_means.png")
    plot_ecm_coverage(run_dir, ecm)
    print("  ecm_coverage.png")
    plot_events_cumulative(run_dir, events)
    print("  events_cumulative.png")
    plot_events_rates(run_dir, events)
    print("  events_rates.png")
    print("Done.")


if __name__ == "__main__":
    main()
