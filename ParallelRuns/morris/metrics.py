"""Reduce one finished run's CSVs to the 10 Morris output metrics.

Column names verified against burn_woundSteppables.py's PlotSteppable headers: field_means.csv
uses col1/col3 (not col1_conc/col3_conc), events_cumulative.csv carries the phago_dead counter.
"""
import numpy as np
import pandas as pd
from pathlib import Path

Y_COLUMNS = [
    "col1_level", "col1_rate", "col3_level", "col3_rate",
    "m1_m2_late", "m1_m2_early", "fib_myo_late", "fib_myo_early",
    "dead_count", "dead_removal_rate",
]


def _latest_run(results_dir):
    runs_dir = Path(results_dir) / "runs"
    runs = sorted(runs_dir.glob("*")) if runs_dir.exists() else []
    return runs[-1] if runs else None


def _at(df, col, mcs):
    return float(np.interp(mcs, df["mcs"].values.astype(float), df[col].values.astype(float)))


def _ratio(num, den):
    """Counts are integers, so a zero denominator floors at 1 — an all-M1 run is a real outcome,
    and dropping its design row would break the Morris trajectory structure."""
    return float(num) / max(float(den), 1.0)


def metrics_from(results_dir, mcs_early, mcs_end, span_days):
    """Returns a dict of the 10 Y values, or None if the run is missing/incomplete.

    The window is passed in (see config.window_for) rather than read from module state: the two
    screens have different day origins, and spawned workers re-import config fresh.
    """
    run = _latest_run(results_dir)
    if run is None:
        return None
    try:
        counts = pd.read_csv(run / "cell_counts.csv")
        fields = pd.read_csv(run / "field_means.csv")
        events = pd.read_csv(run / "events_cumulative.csv")
    except Exception:
        return None
    if min(len(counts), len(fields), len(events)) < 2:
        return None
    # np.interp extrapolates flat past the last sample, so a crashed run would otherwise produce a
    # plausible-looking number instead of an obvious failure.
    if min(counts["mcs"].max(), fields["mcs"].max(), events["mcs"].max()) < mcs_end:
        return None

    t0, t1 = mcs_early, mcs_end

    col1_0, col1_1 = _at(fields, "col1", t0), _at(fields, "col1", t1)
    col3_0, col3_1 = _at(fields, "col3", t0), _at(fields, "col3", t1)
    phago_0, phago_1 = _at(events, "phago_dead", t0), _at(events, "phago_dead", t1)

    return {
        "col1_level": col1_1,
        "col1_rate": (col1_1 - col1_0) / span_days,
        "col3_level": col3_1,
        "col3_rate": (col3_1 - col3_0) / span_days,
        "m1_m2_late": _ratio(_at(counts, "n_M1", t1), _at(counts, "n_M2", t1)),
        "m1_m2_early": _ratio(_at(counts, "n_M1", t0), _at(counts, "n_M2", t0)),
        "fib_myo_late": _ratio(_at(counts, "n_fib", t1), _at(counts, "n_myofib", t1)),
        "fib_myo_early": _ratio(_at(counts, "n_fib", t0), _at(counts, "n_myofib", t0)),
        "dead_count": _at(counts, "n_dead", t1),
        # phago_dead is cumulative, so its increment isolates REMOVAL; net n_dead change would
        # conflate removal with new deaths (age/boundary/wound).
        "dead_removal_rate": (phago_1 - phago_0) / span_days,
    }
