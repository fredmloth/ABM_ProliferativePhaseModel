"""Isometric log-ratio transform for the 6-part initial cell composition (Aitchison 1986).

The six pct_* values must sum to 100 (burn_woundSteppables.py builds cumulative sampling ranges
from them), so they cannot be Morris factors directly — a one-at-a-time step would break the
constraint. ILR maps the composition onto 5 orthonormal coordinates whose every point
back-transforms to a valid composition.
"""
import itertools
import numpy as np
from scipy.linalg import helmert

from . import config as C

PARTS = ["pct_fib", "pct_myo", "pct_mono", "pct_RM", "pct_M1", "pct_M2"]
D = len(PARTS)
# Helmert rows are orthonormal and orthogonal to the ones-vector — a valid ILR basis.
BASIS = helmert(D, full=False)


def composition_to_ilr(pct):
    """6 positive shares (any total) -> 5 ILR coordinates. Scale-invariant."""
    x = np.asarray(pct, dtype=float)
    if x.shape != (D,):
        raise ValueError(f"expected {D} parts, got {x.shape}")
    if np.any(x <= 0):
        raise ValueError("composition parts must be strictly positive")
    return BASIS @ np.log(x / x.sum())


def ilr_to_composition(z, total=100.0):
    """5 ILR coordinates -> 6 shares summing to `total`. Always strictly positive."""
    clr = BASIS.T @ np.asarray(z, dtype=float)
    e = np.exp(clr - clr.max())   # shift before exp for numerical stability; ratios are unchanged
    return total * e / e.sum()


def corner_share_range(bound):
    """Min/max single share over all corner compositions (extremes calibrated on corners, not interior)."""
    shares = [ilr_to_composition(np.array(c) * bound)
              for c in itertools.product((-1.0, 1.0), repeat=D - 1)]
    stacked = np.vstack(shares)
    return float(stacked.min()), float(stacked.max())


def symmetric_bound(max_share=None):
    """Bisect to find the widest symmetric ILR box whose worst-corner share equals max_share."""
    max_share = C.MAX_CORNER_SHARE if max_share is None else max_share
    lo, hi = 1e-6, 3.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if corner_share_range(mid)[1] < max_share:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)
