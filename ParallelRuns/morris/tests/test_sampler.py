import numpy as np
import pytest
from morris import sampler, config as C, ilr

def test_screen_a_problem_shape():
    p = sampler.build_problem("A")
    assert p["num_vars"] == 6
    assert p["names"] == ["ilr_0", "ilr_1", "ilr_2", "ilr_3", "ilr_4", "wound_depth_pct"]
    assert p["bounds"][-1] == list(C.WOUND_DEPTH_BOUNDS)
    b = ilr.symmetric_bound()
    for lo, hi in p["bounds"][:5]:
        assert (lo, hi) == (-b, b)

def test_screen_b_problem_matches_config():
    p = sampler.build_problem("B")
    assert p["num_vars"] == len(C.SCREEN_B_PARAMS)
    assert p["names"] == list(C.SCREEN_B_PARAMS)
    assert p["bounds"][0] == list(C.BOUNDS_B[C.SCREEN_B_PARAMS[0]])

def test_unknown_screen_raises():
    with pytest.raises(ValueError):
        sampler.build_problem("C")

def test_design_row_count_is_r_times_k_plus_one():
    for screen, k in (("A", 6), ("B", len(C.SCREEN_B_PARAMS))):
        problem, X = sampler.generate_design(screen, r=3)
        assert X.shape == (3 * (k + 1), k)

def test_design_is_reproducible_for_a_fixed_seed():
    _, x1 = sampler.generate_design("A", r=3)
    _, x2 = sampler.generate_design("A", r=3)
    assert np.array_equal(x1, x2)

def test_design_respects_bounds():
    problem, X = sampler.generate_design("B", r=3)
    for j, (lo, hi) in enumerate(problem["bounds"]):
        assert X[:, j].min() >= lo - 1e-9 and X[:, j].max() <= hi + 1e-9

def test_screen_a_overrides_are_a_valid_composition():
    problem, X = sampler.generate_design("A", r=3)
    for row in X:
        ov = sampler.x_row_to_overrides("A", problem, row)
        shares = [ov[p] for p in ilr.PARTS]
        assert all(s > 0 for s in shares)
        assert sum(shares) == pytest.approx(100.0)
        assert C.WOUND_DEPTH_BOUNDS[0] - 1e-9 <= ov["wound_depth_pct"] <= C.WOUND_DEPTH_BOUNDS[1] + 1e-9
        assert "ilr_0" not in ov          # ILR coords are internal, never passed to the model
        assert ov["wound_width_pct"] == 60
        assert ov["Dcpinf"] == 0.0712

def test_screen_b_overrides_carry_every_param_and_round_ints():
    problem, X = sampler.generate_design("B", r=3)
    for row in X:
        ov = sampler.x_row_to_overrides("B", problem, row)
        for name in C.SCREEN_B_PARAMS:
            assert name in ov
        assert isinstance(ov["monocyte_recruitment_count"], int)
        assert ov["wound_width_pct"] == 60
