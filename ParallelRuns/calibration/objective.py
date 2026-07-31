"""Objective: score a finished run's CSVs against the calibration targets.
Fit peak-normalized SHAPES; SEM-weighted SSE; myofib region-term down-weighted."""
import numpy as np
import pandas as pd
from pathlib import Path
from . import targets as T
from . import config as C

PENALTY = 1e6

def _latest_run(results_dir: Path):
    runs = sorted((results_dir / "runs").glob("*")) if (results_dir / "runs").exists() else []
    return runs[-1] if runs else None

def _mcs_to_day(mcs):
    return 3.0 + (np.asarray(mcs, dtype=float) - C.BIOLOGY_START_MCS) / C.MCS_PER_DAY

def _log_range_penalty(model_norm, target_norm, floor=1e-3):
    """Squared log-difference between the model curve's own max/min fold-ratio and the target's.

    Needed because the SSE terms below peak-normalize each curve to its own max, which hides
    whether the curve has any dynamic range at all (a flat curve normalizes to ~1.0 everywhere).
    Log space because fold-changes are multiplicative. `floor` guards log(0)/division-by-zero for
    curves that bottom out at exactly zero. Returns 0.0 for an exact match; purely additive.
    """
    model_ratio = max(float(model_norm.max()), floor) / max(float(model_norm.min()), floor)
    target_ratio = max(float(target_norm.max()), floor) / max(float(target_norm.min()), floor)
    return float((np.log(model_ratio) - np.log(target_ratio)) ** 2)

def fitness_from(results_dir):
    """Score the latest run under results_dir against the calibration targets.
    Returns (objective, observables) on success, or (PENALTY, None) on any failure/degenerate run."""
    results_dir = Path(results_dir)
    run = _latest_run(results_dir)
    if run is None:
        return PENALTY, None
    try:
        counts = pd.read_csv(run / "cell_counts.csv")
        regions = pd.read_csv(run / "myofib_regions.csv")
    except Exception:
        return PENALTY, None
    if len(counts) < 2 or len(regions) < 2:
        return PENALTY, None

    day = _mcs_to_day(counts["mcs"].values)
    mac = (counts["n_RM"] + counts["n_M1"] + counts["n_M2"]).values.astype(float)
    rday = _mcs_to_day(regions["mcs"].values)
    marg = regions["myofib_marginal"].values.astype(float)
    mid = regions["myofib_middle"].values.astype(float)

    # --- Term 2: total macrophage, peak-normalized to its own peak over the fit window ---
    mac_i = np.interp(T.MAC_DAYS, day, mac)
    mac_peak = mac_i.max()
    if mac_peak <= 0:
        return PENALTY, None
    mac_norm = mac_i / mac_peak
    sse_mac = float(np.mean(((mac_norm - T.MAC_NORM) / T.MAC_SEM_NORM) ** 2))

    # --- Term 1: myofib, both regions ÷ the MODEL's marginal peak ---
    marg_i = np.interp(T.MYO_DAYS, rday, marg)
    mid_i = np.interp(T.MYO_DAYS, rday, mid)
    marg_peak = marg_i.max()
    if marg_peak <= 0:
        return PENALTY, None
    marg_norm = marg_i / marg_peak
    mid_norm = mid_i / marg_peak
    sse_marg = float(np.mean(((marg_norm - T.MYO_MARG_NORM) / T.MYO_MARG_SEM_NORM) ** 2))
    sse_mid = float(np.mean(((mid_norm - T.MYO_MID_NORM) / T.MYO_MID_SEM_NORM) ** 2))
    sse_myo = 0.5 * (sse_marg + sse_mid)

    # --- Term 3: dynamic-range (log fold-change) penalty, purely additive ---
    sse_range_mac = _log_range_penalty(mac_norm, T.MAC_NORM)
    sse_range_marg = _log_range_penalty(marg_norm, T.MYO_MARG_NORM)
    sse_range_mid = _log_range_penalty(mid_norm, T.MYO_MID_NORM)
    sse_range_myo = 0.5 * (sse_range_marg + sse_range_mid)   # mirrors sse_myo's own combination

    # --- Term 4: necrotic-zone width, normalized to its own max over the fit window ---
    # M1 macrophages are the only cells that phagocytose dead cells, so this term constrains
    # lifespanM1 specifically — macrophages otherwise enter the objective only as n_RM+n_M1+n_M2.
    if "necrotic_width_mm" not in counts.columns:
        return PENALTY, None
    width_i = np.interp(T.WIDTH_DAYS, day, counts["necrotic_width_mm"].values.astype(float))
    width_peak = width_i.max()
    if width_peak <= 0:
        return PENALTY, None
    width_norm = width_i / width_peak
    sse_width = float(np.mean(((width_norm - T.WIDTH_NORM) / T.WIDTH_SEM_NORM) ** 2))
    sse_range_width = _log_range_penalty(width_norm, T.WIDTH_NORM)

    objective = (C.W_MAC * sse_mac + C.W_MYO * sse_myo + C.W_WIDTH * sse_width
                 + C.W_RANGE_MAC * sse_range_mac + C.W_RANGE_MYO * sse_range_myo
                 + C.W_RANGE_WIDTH * sse_range_width)

    observables = {
        "mac_peak_count": float(mac_peak),
        "mac_peak_day": float(T.MAC_DAYS[int(np.argmax(mac_i))]),
        "myofib_marg_peak_count": float(marg_peak),
        "final_n_fib": float(counts["n_fib"].values[-1]),
        "final_n_myofib": float(counts["n_myofib"].values[-1]),
        "sse_mac": sse_mac,
        "sse_myo": sse_myo,
        "sse_range_mac": sse_range_mac,
        "sse_range_myo": sse_range_myo,
        # Model's own fold-ratios, logged so a flat-vs-peaked candidate is diagnosable from
        # ensemble.csv without re-deriving it (near 1.0 = essentially flat).
        "mac_fold_ratio": float(max(float(mac_norm.max()), 1e-3)
                                / max(float(mac_norm.min()), 1e-3)),
        "myofib_marg_fold_ratio": float(max(float(marg_norm.max()), 1e-3)
                                        / max(float(marg_norm.min()), 1e-3)),
        "sse_width": sse_width,
        "sse_range_width": sse_range_width,
        "width_fold_ratio": float(max(float(width_norm.max()), 1e-3)
                                  / max(float(width_norm.min()), 1e-3)),
        "final_necrotic_width_mm": float(counts["necrotic_width_mm"].values[-1]),
    }
    return float(objective), observables
