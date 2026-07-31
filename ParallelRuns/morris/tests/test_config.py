from morris import config as C

def test_fresh_biology_start_matches_the_model_not_calibration():
    # burn_woundSteppables.py:864 -- includes field_relax_mcs.
    import Parameters as P
    assert C.BIOLOGY_START_FRESH_MCS == (P.annealing_total_mcs + P.field_settle_mcs
                                         + P.field_relax_mcs)
    assert C.MCS_PER_DAY == int(P.mcs_per_day)

def test_known_calibration_discrepancy_is_exactly_field_relax_mcs():
    # Documented, deliberately unfixed (user call 2026-07-29): calibration/config.py omits
    # field_relax_mcs. This test exists so the gap can never silently change size.
    import Parameters as P
    from calibration import config as CC
    assert C.BIOLOGY_START_FRESH_MCS - CC.BIOLOGY_START_MCS == P.field_relax_mcs

def test_screen_time_origins():
    assert C.USES_SNAPSHOT == {"A": False, "B": True}
    assert C.day_to_mcs(3.0, from_snapshot=False) == C.BIOLOGY_START_FRESH_MCS
    assert C.day_to_mcs(3.0, from_snapshot=True) == 0
    assert C.day_to_mcs(11.0, from_snapshot=True) == 8 * C.MCS_PER_DAY

def test_window_for_each_screen():
    assert C.DAY_EARLY == 7.0 and C.DAY_END == 11.0
    a = C.window_for("A")
    assert a["mcs_early"] == C.BIOLOGY_START_FRESH_MCS + 4 * C.MCS_PER_DAY
    assert a["mcs_end"] == C.BIOLOGY_START_FRESH_MCS + 8 * C.MCS_PER_DAY
    # +1: CC3D's last logged MCS is steps-1, so run_steps must overshoot mcs_end by one to
    # actually reach it (metrics.py's completeness guard checks max(mcs) >= mcs_end).
    assert a["run_steps"] == a["mcs_end"] + 1 and a["span_days"] == 4.0
    b = C.window_for("B")
    assert b["mcs_early"] == 4 * C.MCS_PER_DAY
    assert b["run_steps"] == 8 * C.MCS_PER_DAY + 1
    # Screen B skips ~4700 MCS of annealing per run — the whole point of the snapshot.
    assert b["run_steps"] < a["run_steps"]

def test_set_days_shifts_the_window():
    early, end = C.DAY_EARLY, C.DAY_END
    try:
        C.set_days(4.0, 5.0)
        w = C.window_for("A")
        assert w["mcs_early"] == C.day_to_mcs(4.0) and w["span_days"] == 1.0
    finally:
        C.set_days(early, end)
    assert C.window_for("A")["run_steps"] == C.day_to_mcs(11.0) + 1

def test_snapshot_paths_are_per_seed():
    paths = {C.snapshot_path(s) for s in C.SEEDS[:C.N_SEEDS]}
    assert len(paths) == C.N_SEEDS
    assert C.SNAPSHOT_GEN_STEPS > C.BIOLOGY_START_FRESH_MCS

def test_screen_b_has_14_params_all_bounded():
    assert len(C.SCREEN_B_PARAMS) == 14
    assert len(set(C.SCREEN_B_PARAMS)) == 14
    for p in C.SCREEN_B_PARAMS:
        lo, hi = C.BOUNDS_B[p]
        assert lo < hi, p

def test_excluded_params_are_absent_from_screen_b():
    # User calls 2026-07-29: these stay fixed, never screened.
    for p in ("sigmoid_base_rate", "Gmax", "PDGF_conc_halfmaxgrowth", "p_phago",
              "lifespanFib", "lifespanMyo", "lifespanM1", "lifespanM2", "wound_width_pct",
              "fib_ECM_secretion", "mfib_ECM_secretion"):
        assert p not in C.SCREEN_B_PARAMS

def test_inh_damps_ecm_bound_is_magnitude_anchored_not_at_the_default():
    # Parameters.py's own default (1) is far above DAMPS's real ~1e-4 working magnitude, making
    # the deposition gate a no-op there -- the Morris bound must NOT be centered on it.
    lo, hi = C.BOUNDS_B["inh_DAMPS_ECM"]
    assert lo == 1e-5 and hi == 1e-3

def test_macrophage_weights_bounded_zero_to_one():
    for p in ("weight_m_to_m0", "weight_m0_to_m1_PI", "weight_m0_to_m1_AI",
              "weight_m1_to_m2", "weight_m1_to_m2_DAMPS"):
        assert C.BOUNDS_B[p] == (0.0, 1.0)

def test_weight_f_to_mf_keeps_the_tight_calibration_bound():
    from calibration import config as CC
    assert C.BOUNDS_B["weight_f_to_mf"] == CC.BOUNDS["weight_f_to_mf"] == (0.0, 0.1)

def test_fixed_overrides_lock_decay_and_wound_width():
    from calibration import config as CC
    for k, v in CC.FIXED_OVERRIDES.items():
        assert C.FIXED_OVERRIDES[k] == v
    assert C.FIXED_OVERRIDES["wound_width_pct"] == 60

def test_budget_constants():
    assert C.NUM_LEVELS == 4 and C.R_TRAJECTORIES == 10
    assert C.N_SEEDS == 3 and C.SEEDS[:C.N_SEEDS] == [1, 2, 3]

def test_screen_a_composition_ceiling_and_depth_range():
    assert C.MAX_CORNER_SHARE == 40.0        # user call 2026-07-29; the ~5.3% floor is emergent
    assert C.WOUND_DEPTH_BOUNDS == (20.0, 80.0)
