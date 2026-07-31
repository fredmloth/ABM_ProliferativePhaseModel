import numpy as np
from calibration import targets as T

def test_macrophage_targets_peak_normalized():
    assert list(T.MAC_DAYS) == [3, 7, 10, 14]
    # day 7 is the peak → normalized to exactly 1.0
    assert np.isclose(T.MAC_NORM[1], 1.0)
    np.testing.assert_allclose(T.MAC_NORM, [0.25529, 1.0, 0.99247, 0.88018], atol=1e-4)
    assert (T.MAC_SEM_NORM >= 0.01).all()

def test_myofib_targets_share_marginal_peak():
    assert list(T.MYO_DAYS) == [3, 7, 15]
    # marginal day15 is the shared peak → marginal normalized to 1.0 there
    assert np.isclose(T.MYO_MARG_NORM[2], 1.0)
    # middle is normalized by the SAME marginal peak (preserves the gradient)
    np.testing.assert_allclose(T.MYO_MID_NORM, [0.01519, 0.01712, 0.14830], atol=1e-4)
    # the SD=0 middle-day3 SEM is floored, not zero
    assert (T.MYO_MID_SEM_NORM >= 0.01).all()
