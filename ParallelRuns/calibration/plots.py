"""Sanity + validation plots for a calibration run."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pathlib import Path
from . import config as C
from . import targets as T
from .objective import _mcs_to_day, _latest_run

def param_vs_outcome(ensemble_csv, out_dir):
    """One scatter per free param vs fitness, and vs mac_peak_count. The 'is anything off' check:
    flat = no effect; runs to a bound edge = bound too tight; wild = model/data problem."""
    out_dir = Path(out_dir); out_dir.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(ensemble_csv)
    df = df[df["fitness"] < 1e6]  # drop degenerate/penalty evals
    paths = []
    for outcome in ("fitness", "mac_peak_count"):
        if outcome not in df.columns:
            continue
        for p in C.FREE_PARAMS:
            if p not in df.columns:
                continue
            fig, ax = plt.subplots(figsize=(4, 3))
            ax.scatter(df[p], df[outcome], s=10, alpha=0.6)
            ax.set_xlabel(p); ax.set_ylabel(outcome)
            ax.set_title(f"{p} vs {outcome}")
            fig.tight_layout()
            path = out_dir / f"scatter_{outcome}_{p}.png"
            fig.savefig(path, dpi=120); plt.close(fig)
            paths.append(str(path))
    return paths

def validation_overlay(results_dir, out_dir):
    """Overlay a run's normalized macrophage + myofib(marginal/middle) curves on the target points."""
    out_dir = Path(out_dir); out_dir.mkdir(parents=True, exist_ok=True)
    run = _latest_run(Path(results_dir))
    counts = pd.read_csv(run / "cell_counts.csv")
    regions = pd.read_csv(run / "myofib_regions.csv")
    day = _mcs_to_day(counts["mcs"].values)
    mac = (counts["n_RM"] + counts["n_M1"] + counts["n_M2"]).values.astype(float)
    rday = _mcs_to_day(regions["mcs"].values)
    marg = regions["myofib_marginal"].values.astype(float)
    mid = regions["myofib_middle"].values.astype(float)

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 4))
    mac_n = mac / mac.max() if mac.max() > 0 else mac
    a1.plot(day, mac_n, label="model")
    a1.errorbar(T.MAC_DAYS, T.MAC_NORM, yerr=T.MAC_SEM_NORM, fmt="o", label="Lateef")
    a1.set_title("total macrophage (norm)"); a1.set_xlabel("post-burn day"); a1.legend()

    mp = marg.max() if marg.max() > 0 else 1.0
    a2.plot(rday, marg / mp, label="model marginal")
    a2.plot(rday, mid / mp, label="model middle")
    a2.errorbar(T.MYO_DAYS, T.MYO_MARG_NORM, yerr=T.MYO_MARG_SEM_NORM, fmt="o", label="Chen marg")
    a2.errorbar(T.MYO_DAYS, T.MYO_MID_NORM, yerr=T.MYO_MID_SEM_NORM, fmt="s", label="Chen mid")
    a2.set_title("myofibroblast (norm)"); a2.set_xlabel("post-burn day"); a2.legend()
    fig.tight_layout()
    path = out_dir / "validation_overlay.png"
    fig.savefig(path, dpi=120); plt.close(fig)
    return str(path)
