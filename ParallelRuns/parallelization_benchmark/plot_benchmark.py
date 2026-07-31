"""Plots for the parallelization speedup benchmark: a heatmap of s/MCS across the
NumberOfProcessors x n_solver_procs grid (solver on), and a bar chart of the solver-off baseline
(NumberOfProcessors alone). Consumes benchmark_run.py's CSV. matplotlib.use("Agg") first, so this
runs headless on a Snellius compute node (same setup as morris/plots.py)."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

# dataviz skill palette (references/palette.md): sequential magnitude uses one hue, light->dark.
SEQUENTIAL_CMAP = "Blues"
BAR_COLOR = "#2a78d6"


def _save(fig, out_dir, filename):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / filename
    fig.savefig(out_path, dpi=150)
    plt.close(fig)
    return out_path


def _load_df(csv_path):
    df = pd.read_csv(csv_path)
    # csv.DictWriter wrote Python bools as the literal strings "True"/"False"; pandas would
    # otherwise treat any non-empty string (including "False") as truthy under astype(bool).
    df["use_parallel_solver"] = df["use_parallel_solver"].astype(str).map({"True": True, "False": False})
    n_failed = (df["returncode"] != 0).sum()
    if n_failed:
        print(f"_load_df: dropping {n_failed}/{len(df)} failed rows (returncode != 0)")
    return df[df["returncode"] == 0]


def heatmap(df, out_dir):
    """Heatmap of mean s/MCS across the NumberOfProcessors x n_solver_procs grid (solver on)."""
    on = df[df["use_parallel_solver"]].copy()
    if on.empty:
        raise ValueError("heatmap: no successful solver-on rows to plot (all failed or were filtered out)")
    on["n_solver_procs"] = on["n_solver_procs"].astype(int)
    pivot = on.pivot_table(index="number_of_processors", columns="n_solver_procs",
                            values="s_per_mcs", aggfunc="mean")
    pivot = pivot.sort_index().sort_index(axis=1)

    fig, ax = plt.subplots(figsize=(1.1 * len(pivot.columns) + 2, 0.6 * len(pivot.index) + 2))
    im = ax.imshow(pivot.to_numpy(), cmap=SEQUENTIAL_CMAP, aspect="auto")

    ax.set_xticks(range(len(pivot.columns)))
    ax.set_xticklabels(pivot.columns)
    ax.set_yticks(range(len(pivot.index)))
    ax.set_yticklabels(pivot.index)
    ax.set_xlabel("n_solver_procs (FiPy MPI ranks)")
    ax.set_ylabel("NumberOfProcessors (Potts kernel)")

    vmax = pivot.to_numpy().max()
    for i in range(pivot.shape[0]):
        for j in range(pivot.shape[1]):
            val = pivot.iat[i, j]
            text_color = "white" if val > 0.6 * vmax else "#0b0b0b"
            ax.text(j, i, f"{val:.3f}", ha="center", va="center", color=text_color, fontsize=8)

    cbar = fig.colorbar(im, ax=ax)
    cbar.set_label("s/MCS (lower is better)")
    ax.set_title("Parallelization benchmark: s/MCS, solver on")
    fig.tight_layout()
    return str(_save(fig, out_dir, "parallelization_heatmap.png"))


def solver_off_baseline_bar(df, out_dir):
    """Bar chart of mean s/MCS vs. NumberOfProcessors with the parallel FiPy solver off."""
    off = df[~df["use_parallel_solver"]]
    grouped = off.groupby("number_of_processors")["s_per_mcs"].mean().sort_index()

    fig, ax = plt.subplots(figsize=(6, 5))
    ax.bar([str(n) for n in grouped.index], grouped.to_numpy(), color=BAR_COLOR)
    ax.set_xlabel("NumberOfProcessors (Potts kernel)")
    ax.set_ylabel("s/MCS (lower is better)")
    ax.set_title("Parallelization benchmark: solver-off baseline")
    fig.tight_layout()
    return str(_save(fig, out_dir, "parallelization_baseline_bar.png"))


def render_all(csv_path, out_dir):
    """Load the benchmark CSV and render both the heatmap and baseline bar chart."""
    df = _load_df(csv_path)
    return {"heatmap": heatmap(df, out_dir), "baseline_bar": solver_off_baseline_bar(df, out_dir)}


if __name__ == "__main__":
    import sys
    csv_arg = sys.argv[1] if len(sys.argv) > 1 else "parallelization_benchmark.csv"
    out_dir_arg = sys.argv[2] if len(sys.argv) > 2 else "."
    print(render_all(csv_arg, out_dir_arg))
