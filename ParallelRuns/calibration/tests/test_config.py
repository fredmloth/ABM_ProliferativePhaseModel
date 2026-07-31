from calibration import config as C

def test_free_params_and_bounds_consistent():
    assert C.FREE_PARAMS == ["weight_m_to_m0", "weight_m0_to_m1_PI", "weight_m0_to_m1_AI",
                             "weight_m1_to_m2", "weight_m1_to_m2_DAMPS", "weight_f_to_mf",
                             "monocyte_recruitment_count", "p_phago"]
    for p in C.FREE_PARAMS:
        lo, hi = C.BOUNDS[p]
        assert lo < hi
    assert "monocyte_recruitment_count" in C.INT_PARAMS

def test_run_length_reaches_day15():
    # post-burn day 15 = biology day 12 = biology_start + 12*mcs_per_day
    assert C.RUN_STEPS == C.BIOLOGY_START_MCS + 12 * C.MCS_PER_DAY

def test_day_mapping_fresh_mode():
    """Fresh runs anneal, so mcs=BIOLOGY_START_MCS is post-burn day 3 and RUN_STEPS is day 15."""
    from calibration import objective as O
    assert O._mcs_to_day(C.BIOLOGY_START_MCS) == 3.0
    assert O._mcs_to_day(C.RUN_STEPS) == 15.0

def test_day_mapping_snapshot_mode(monkeypatch):
    """Snapshot runs start biology at mcs=0 (burn_woundSteppables.py:852), so CALIB_SNAPSHOT must
    zero BIOLOGY_START_MCS and shorten RUN_STEPS or every fitted point shifts by 1.4 days."""
    from calibration import objective as O
    monkeypatch.setattr(C, "BIOLOGY_START_MCS", 0)
    monkeypatch.setattr(C, "RUN_STEPS", 12 * C.MCS_PER_DAY)
    assert O._mcs_to_day(0) == 3.0
    assert O._mcs_to_day(C.RUN_STEPS) == 15.0

def test_lifespan_bounds_are_six_to_fifteen_days():
    """The d=4 search varies only these four; bounds derive from mcs_per_day, not hardcoded."""
    for p in ("lifespanFib", "lifespanMyo", "lifespanM1", "lifespanM2"):
        assert p in C.BOUNDS, f"{p} missing from BOUNDS"
        assert p in C.INT_PARAMS, f"{p} must be integer-valued (MCS)"
        lo, hi = C.BOUNDS[p]
        assert lo == 6 * C.MCS_PER_DAY
        assert hi == 15 * C.MCS_PER_DAY
