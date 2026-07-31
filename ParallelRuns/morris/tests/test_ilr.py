import numpy as np
import pytest
from morris import ilr, config as C

def test_parts_match_parameters_order():
    assert ilr.PARTS == ["pct_fib", "pct_myo", "pct_mono", "pct_RM", "pct_M1", "pct_M2"]
    assert ilr.D == 6

def test_basis_is_orthonormal_and_sums_to_zero():
    V = ilr.BASIS
    assert V.shape == (5, 6)
    assert np.allclose(V @ V.T, np.eye(5))
    assert np.allclose(V @ np.ones(6), 0.0)

def test_uniform_composition_is_the_origin():
    z = ilr.composition_to_ilr(np.full(6, 100.0 / 6))
    assert np.allclose(z, 0.0)

def test_round_trip_ilr_to_composition_and_back():
    rng = np.random.default_rng(0)
    for _ in range(50):
        z = rng.normal(scale=0.8, size=5)
        comp = ilr.ilr_to_composition(z)
        assert np.isclose(comp.sum(), 100.0)
        assert np.all(comp > 0)
        assert np.allclose(ilr.composition_to_ilr(comp), z)

def test_composition_is_scale_invariant():
    a = ilr.composition_to_ilr([10, 20, 30, 10, 20, 10])
    b = ilr.composition_to_ilr([1, 2, 3, 1, 2, 1])
    assert np.allclose(a, b)

def test_rejects_nonpositive_parts():
    # log(0) is undefined; a zero share is outside the simplex ILR is defined on.
    try:
        ilr.composition_to_ilr([0, 20, 20, 20, 20, 20])
    except ValueError:
        return
    raise AssertionError("expected ValueError for a zero part")

def test_corner_share_range_is_monotone_in_the_bound():
    # Wider box -> more extreme corner compositions, in both directions.
    lo_small, hi_small = ilr.corner_share_range(0.5)
    lo_big, hi_big = ilr.corner_share_range(1.5)
    assert lo_big < lo_small and hi_big > hi_small

def test_symmetric_bound_caps_the_worst_corner_share():
    b = ilr.symmetric_bound()
    lo, hi = ilr.corner_share_range(b)
    assert hi == pytest.approx(C.MAX_CORNER_SHARE, abs=1e-3)
    # Numerically validated 2026-07-29: b ~= 0.5708 gives corners spanning 5.30%..40.00%.
    assert b == pytest.approx(0.5708, abs=1e-3)
    assert lo == pytest.approx(5.30, abs=0.05)

def test_bound_is_calibrated_on_corners_not_single_share_extremes():
    # The rejected derivation ("one type at 40%, rest equal") yields a far wider box.
    b = ilr.symmetric_bound()
    comp = np.full(ilr.D, (100.0 - C.MAX_CORNER_SHARE) / (ilr.D - 1))
    comp[0] = C.MAX_CORNER_SHARE
    assert np.max(np.abs(ilr.composition_to_ilr(comp))) > b

def test_every_corner_composition_is_valid():
    b = ilr.symmetric_bound()
    lo, hi = ilr.corner_share_range(b)
    assert 0.0 < lo < hi < 100.0
