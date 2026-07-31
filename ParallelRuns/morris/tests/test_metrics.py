import numpy as np
import pandas as pd
import pytest
from morris import metrics, config as C

WIN = C.window_for("A")

def _m(results_dir):
    return metrics.metrics_from(results_dir, WIN["mcs_early"], WIN["mcs_end"], WIN["span_days"])

def _write_run(tmp_path, *, last_mcs=None, n_M2_end=10, n_myofib_end=10):
    """Build a minimal Results/runs/<ts>/ tree with linear-in-MCS series."""
    run = tmp_path / "runs" / "20260729_000000"
    run.mkdir(parents=True)
    last = WIN["mcs_end"] if last_mcs is None else last_mcs
    mcs = np.linspace(0, last, 25).astype(int)
    frac = mcs / max(last, 1)
    pd.DataFrame({
        "mcs": mcs, "n_fib": (100 * frac).astype(int), "n_myofib": np.full(25, n_myofib_end),
        "n_mono": 5, "n_RM": 5, "n_M1": 20, "n_M2": np.full(25, n_M2_end),
        "n_dead": (200 - 100 * frac).astype(int),
    }).to_csv(run / "cell_counts.csv", index=False)
    pd.DataFrame({
        "mcs": mcs, "PI": 0.0, "AI": 0.0, "PDGF": 0.0, "MMP": 0.0, "DAMPS": 0.0,
        "col1": 2.0 * frac, "col3": 4.0 * frac,
    }).to_csv(run / "field_means.csv", index=False)
    pd.DataFrame({"mcs": mcs, "phago_dead": 50 * frac}).to_csv(
        run / "events_cumulative.csv", index=False)
    return tmp_path

def test_y_columns_are_the_ten_spec_metrics_in_order():
    assert metrics.Y_COLUMNS == [
        "col1_level", "col1_rate", "col3_level", "col3_rate",
        "m1_m2_late", "m1_m2_early", "fib_myo_late", "fib_myo_early",
        "dead_count", "dead_removal_rate"]

def test_extracts_levels_and_rates(tmp_path):
    m = _m(_write_run(tmp_path))
    span, t0, t1 = WIN["span_days"], WIN["mcs_early"], WIN["mcs_end"]
    # col1 rises linearly 0->2.0 across the whole run; mcs_end is the final sample.
    assert m["col1_level"] == pytest.approx(2.0, rel=1e-3)
    assert m["col3_level"] == pytest.approx(4.0, rel=1e-3)
    assert m["col1_rate"] == pytest.approx((2.0 - 2.0 * t0 / t1) / span, rel=1e-3)
    assert m["dead_removal_rate"] == pytest.approx((50.0 - 50.0 * t0 / t1) / span, rel=1e-3)

def test_ratios_use_counts_at_the_two_timepoints(tmp_path):
    m = _m(_write_run(tmp_path))
    assert m["m1_m2_late"] == pytest.approx(2.0)     # 20 / 10
    assert m["m1_m2_early"] == pytest.approx(2.0)
    assert m["fib_myo_late"] == pytest.approx(10.0)  # 100 / 10 at the end
    assert m["fib_myo_early"] < m["fib_myo_late"]    # n_fib rises over the run

def test_zero_denominator_floors_at_one_instead_of_dropping_the_row(tmp_path):
    m = _m(_write_run(tmp_path, n_M2_end=0))
    assert m["m1_m2_late"] == pytest.approx(20.0)    # 20 / max(0, 1)
    assert np.isfinite(m["m1_m2_late"])

def test_incomplete_run_returns_none_rather_than_extrapolating(tmp_path):
    assert _m(_write_run(tmp_path, last_mcs=WIN["mcs_end"] // 2)) is None

def test_missing_results_dir_returns_none(tmp_path):
    assert _m(tmp_path / "nope") is None

def test_screen_b_window_reads_the_same_run_at_its_own_origin(tmp_path):
    # Screen B's day-11 is MCS 8*MCS_PER_DAY, not 4700+8*MCS_PER_DAY.
    wb = C.window_for("B")
    run = tmp_path / "runs" / "20260729_000000"
    run.mkdir(parents=True)
    mcs = np.linspace(0, wb["mcs_end"], 25).astype(int)
    frac = mcs / wb["mcs_end"]
    pd.DataFrame({"mcs": mcs, "n_fib": 50, "n_myofib": 10, "n_mono": 5, "n_RM": 5,
                  "n_M1": 20, "n_M2": 10, "n_dead": 100}).to_csv(run / "cell_counts.csv", index=False)
    pd.DataFrame({"mcs": mcs, "PI": 0.0, "AI": 0.0, "PDGF": 0.0, "MMP": 0.0, "DAMPS": 0.0,
                  "col1": 2.0 * frac, "col3": 0.0}).to_csv(run / "field_means.csv", index=False)
    pd.DataFrame({"mcs": mcs, "phago_dead": 50 * frac}).to_csv(
        run / "events_cumulative.csv", index=False)
    m = metrics.metrics_from(tmp_path, wb["mcs_early"], wb["mcs_end"], wb["span_days"])
    assert m is not None and m["col1_level"] == pytest.approx(2.0, rel=1e-3)
