"""SALib Morris analysis, one pass per output metric, plus the replicate noise floor.

Morris takes exactly one Y per design row, so replicate seeds are averaged; their spread is
reported separately (noise_floor_<screen>.csv) because it is the only way to tell a genuinely
nonlinear/interacting parameter (high sigma) from plain simulation noise.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from SALib.analyze import morris as morris_analyze

from . import config as C, metrics


def analyze_screen(screen, out_dir):
    """Run SALib Morris analysis for one screen's design + runs, writing indices and noise-floor CSVs."""
    out_dir = Path(out_dir)
    problem = json.loads((out_dir / f"problem_{screen}.json").read_text())
    design = pd.read_csv(out_dir / f"design_{screen}.csv").sort_values("row")
    X = design[problem["names"]].to_numpy(dtype=float)

    # Per-screen file (runner.py writes morris_runs_<screen>.csv); the screen-column filter below
    # is kept as a defensive check, not the isolation mechanism itself.
    runs = pd.read_csv(out_dir / f"morris_runs_{screen}.csv")
    runs = runs[runs["screen"].astype(str) == str(screen)]

    grouped = runs.groupby("row")[metrics.Y_COLUMNS]
    means = grouped.mean().reindex(range(len(X)))
    sds = grouped.std(ddof=0).reindex(range(len(X)))

    missing = sorted(means.index[means.isna().any(axis=1)].tolist())
    if missing:
        raise ValueError(
            f"screen {screen}: {len(missing)} design row(s) have no usable result and Morris "
            f"cannot be computed with gaps — re-run these rows: {missing}")

    records = []
    for y in metrics.Y_COLUMNS:
        # num_levels and seed MUST match the sampling call (SALib documents this as a hard
        # requirement that otherwise silently yields wrong indices).
        Si = morris_analyze.analyze(problem, X, means[y].to_numpy(dtype=float),
                                    num_levels=C.NUM_LEVELS, seed=C.SAMPLE_SEED)
        for i, name in enumerate(Si["names"]):
            records.append({"output": y, "name": name,
                            "mu": float(Si["mu"][i]), "mu_star": float(Si["mu_star"][i]),
                            "sigma": float(Si["sigma"][i]),
                            "mu_star_conf": float(Si["mu_star_conf"][i])})

    indices_path = out_dir / f"morris_indices_{screen}.csv"
    pd.DataFrame.from_records(records).to_csv(indices_path, index=False)

    noise_path = out_dir / f"noise_floor_{screen}.csv"
    pd.DataFrame({"output": metrics.Y_COLUMNS,
                  "mean_replicate_sd": [float(sds[y].mean()) for y in metrics.Y_COLUMNS],
                  "mean_abs_value": [float(np.abs(means[y]).mean()) for y in metrics.Y_COLUMNS],
                  }).to_csv(noise_path, index=False)

    return {"indices_csv": str(indices_path), "noise_csv": str(noise_path)}
