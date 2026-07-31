import numpy as np, pandas as pd
from pathlib import Path
from calibration import objective as O
from calibration import config as C
from calibration import targets as T

def _write_run(tmp_path, mac_by_day, marg_by_day, mid_by_day, width_by_day=None):
    """Write synthetic CSVs whose per-day values equal the given day→value dicts."""
    run = tmp_path / "runs" / "20260101_000000"
    run.mkdir(parents=True)
    if width_by_day is None:
        width_by_day = {d: v for d, v in zip(T.WIDTH_DAYS, T.WIDTH_NORM * 6.9)}
    days = sorted(set(list(mac_by_day) + list(marg_by_day) + list(mid_by_day) + list(width_by_day)))
    mcs = [C.BIOLOGY_START_MCS + int((d - 3) * C.MCS_PER_DAY) for d in days]
    counts = pd.DataFrame({"mcs": mcs, "n_fib": 10, "n_myofib": 10, "n_mono": 0,
                           "n_RM": [mac_by_day.get(d, 0) for d in days],
                           "n_M1": 0, "n_M2": 0, "n_dead": 0,
                           "necrotic_width_mm": [width_by_day.get(d, 0.0) for d in days]})
    counts.to_csv(run / "cell_counts.csv", index=False)
    regions = pd.DataFrame({"mcs": mcs,
                            "myofib_marginal": [marg_by_day.get(d, 0) for d in days],
                            "myofib_middle":   [mid_by_day.get(d, 0) for d in days],
                            "myofib_outside": 0})
    regions.to_csv(run / "myofib_regions.csv", index=False)
    return tmp_path

def test_perfect_match_is_near_zero(tmp_path):
    # model curves whose normalized shape equals the targets exactly
    mac = {d: v for d, v in zip(T.MAC_DAYS, T.MAC_NORM * 1000)}
    marg = {d: v for d, v in zip(T.MYO_DAYS, T.MYO_MARG_NORM * 100)}
    mid  = {d: v for d, v in zip(T.MYO_DAYS, T.MYO_MID_NORM * 100)}
    fit, obs = O.fitness_from(_write_run(tmp_path, mac, marg, mid))
    assert fit < 1e-6
    assert obs is not None and obs["sse_mac"] < 1e-9

def test_wrong_shape_is_large(tmp_path):
    # flat macrophage (no peak structure) + flat myofib → large error
    mac = {d: 500 for d in T.MAC_DAYS}
    marg = {d: 50 for d in T.MYO_DAYS}
    mid  = {d: 50 for d in T.MYO_DAYS}
    fit, obs = O.fitness_from(_write_run(tmp_path, mac, marg, mid))
    assert fit > 1.0

def test_missing_run_returns_penalty(tmp_path):
    fit, obs = O.fitness_from(tmp_path)   # no runs/ dir
    assert fit == O.PENALTY and obs is None

# --- Range-penalty term (2026-07-28) ---

def test_log_range_penalty_zero_for_matching_ratio():
    a = np.array([1.0, 4.0, 2.0])
    assert O._log_range_penalty(a, a) == 0.0
    # max/min is scale-invariant, so a rescaled copy of the target is still a perfect match
    assert O._log_range_penalty(a * 100.0, a) == 0.0

def test_log_range_penalty_flat_scores_worse_than_peaked():
    """THE behaviour being fixed: against the real macrophage target, a flat curve must score a
    strictly HIGHER (worse) range penalty than a curve with the target's own rise/peak/decline."""
    flat = np.ones(len(T.MAC_NORM))
    peaked = T.MAC_NORM.copy()
    p_flat = O._log_range_penalty(flat, T.MAC_NORM)
    p_peak = O._log_range_penalty(peaked, T.MAC_NORM)
    assert p_peak == 0.0
    assert p_flat > p_peak
    # closed form: a flat curve's own ratio is 1, so ln(1) - ln(target ratio) = -ln(3.917)
    assert np.isclose(p_flat, np.log(T.MAC_NORM.max() / T.MAC_NORM.min()) ** 2)
    assert np.isclose(p_flat, 1.8641, atol=1e-4)

def test_log_range_penalty_floor_handles_zero_min():
    # a curve that never leaves zero must not raise, and must not produce inf/nan
    p = O._log_range_penalty(np.zeros(3), T.MYO_MID_NORM)
    assert np.isfinite(p) and p > 0.0

def test_flat_run_penalized_more_than_target_shaped_run(tmp_path_factory):
    """End-to-end through fitness_from: the flat run must lose on BOTH new range terms and on the
    total objective, and its logged fold-ratios must show why."""
    flat_dir = tmp_path_factory.mktemp("flat")
    peak_dir = tmp_path_factory.mktemp("peak")
    fit_flat, obs_flat = O.fitness_from(_write_run(
        flat_dir,
        {d: 500 for d in T.MAC_DAYS},
        {d: 50 for d in T.MYO_DAYS},
        {d: 50 for d in T.MYO_DAYS}))
    fit_peak, obs_peak = O.fitness_from(_write_run(
        peak_dir,
        {d: v for d, v in zip(T.MAC_DAYS, T.MAC_NORM * 1000)},
        {d: v for d, v in zip(T.MYO_DAYS, T.MYO_MARG_NORM * 100)},
        {d: v for d, v in zip(T.MYO_DAYS, T.MYO_MID_NORM * 100)}))
    assert obs_flat["sse_range_mac"] > obs_peak["sse_range_mac"]
    assert obs_flat["sse_range_myo"] > obs_peak["sse_range_myo"]
    assert fit_flat > fit_peak
    # diagnostics make the failure mode readable straight from the log
    assert np.isclose(obs_flat["mac_fold_ratio"], 1.0)
    assert np.isclose(obs_peak["mac_fold_ratio"], T.MAC_NORM.max() / T.MAC_NORM.min())

def test_range_weights_fold_into_objective(tmp_path):
    """The objective must equal the documented weighted sum of all four terms — guards against the
    new term being computed but not actually added."""
    fit, obs = O.fitness_from(_write_run(
        tmp_path,
        {d: 500 for d in T.MAC_DAYS},
        {d: 50 for d in T.MYO_DAYS},
        {d: 50 for d in T.MYO_DAYS}))
    expected = (C.W_MAC * obs["sse_mac"] + C.W_MYO * obs["sse_myo"]
                + C.W_RANGE_MAC * obs["sse_range_mac"] + C.W_RANGE_MYO * obs["sse_range_myo"])
    assert np.isclose(fit, expected)

def test_flat_width_is_penalized(tmp_path):
    """A wound that never shrinks must score worse than one matching the target decline."""
    mac = {d: v for d, v in zip(T.MAC_DAYS, T.MAC_NORM * 1000)}
    marg = {d: v for d, v in zip(T.MYO_DAYS, T.MYO_MARG_NORM * 100)}
    mid = {d: v for d, v in zip(T.MYO_DAYS, T.MYO_MID_NORM * 100)}
    flat = {d: 6.9 for d in T.WIDTH_DAYS}
    fit_flat, obs_flat = O.fitness_from(_write_run(tmp_path / "a", mac, marg, mid, flat))
    fit_good, _ = O.fitness_from(_write_run(tmp_path / "b", mac, marg, mid))
    assert fit_flat > fit_good
    assert obs_flat["width_fold_ratio"] == 1.0
