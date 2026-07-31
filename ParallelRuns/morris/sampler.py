"""Morris design generation and design-row -> run_one override mapping."""
import numpy as np
from SALib.sample import morris as morris_sample

from . import config as C, ilr

SCREENS = ("A", "B")


def build_problem(screen):
    """SALib problem dict. Screen A's factors are ILR contrasts, never the raw percentages."""
    if screen == "A":
        b = ilr.symmetric_bound()
        names = [f"ilr_{i}" for i in range(ilr.D - 1)] + ["wound_depth_pct"]
        bounds = [[-b, b] for _ in range(ilr.D - 1)] + [list(C.WOUND_DEPTH_BOUNDS)]
    elif screen == "B":
        names = list(C.SCREEN_B_PARAMS)
        bounds = [list(C.BOUNDS_B[n]) for n in names]
    else:
        raise ValueError(f"unknown screen {screen!r}; expected one of {SCREENS}")
    return {"num_vars": len(names), "names": names, "bounds": bounds}


def generate_design(screen, r=None):
    """(problem, X) with X of shape (r*(k+1), k). Seeded so it is byte-identical on re-generation."""
    problem = build_problem(screen)
    X = morris_sample.sample(problem, N=int(r or C.R_TRAJECTORIES),
                             num_levels=C.NUM_LEVELS, seed=C.SAMPLE_SEED)
    return problem, np.asarray(X, dtype=float)


def x_row_to_overrides(screen, problem, row):
    """One design row -> the Parameters.py overrides run_one() should apply."""
    ov = dict(C.FIXED_OVERRIDES)
    if screen == "A":
        for name, share in zip(ilr.PARTS, ilr.ilr_to_composition(np.asarray(row[:ilr.D - 1]))):
            ov[name] = float(share)
        ov["wound_depth_pct"] = float(row[ilr.D - 1])
    elif screen == "B":
        for name, value in zip(problem["names"], np.asarray(row, dtype=float)):
            ov[name] = int(round(value)) if name in C.INT_PARAMS_B else float(value)
    else:
        raise ValueError(f"unknown screen {screen!r}; expected one of {SCREENS}")
    return ov
