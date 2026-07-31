"""Morris screening configuration — two screens (A: initial conditions, B: mechanistic).

Every bound here is an UNANCHORED PLACEHOLDER unless its comment says otherwise.
"""
import os
import sys

_REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
# Import the model's Parameters (constants only) for the time mapping, so it can't drift.
sys.path.insert(0, os.path.join(_REPO, "Model", "Simulation"))
import Parameters as _P  # noqa: E402

MODEL_DIR = os.path.join(_REPO, "Model")

# --- Time mapping. Two origins: fresh anneal vs snapshot load. ---
# calibration/config.py omits field_relax_mcs and is ~200 MCS out; left alone on purpose so the
# in-flight calibration matrix stays self-consistent. Do not "fix" it.
BIOLOGY_START_FRESH_MCS = int(_P.annealing_total_mcs + _P.field_settle_mcs + _P.field_relax_mcs)
MCS_PER_DAY = int(_P.mcs_per_day)

# Screen B loads a pre-annealed snapshot, which sets _biology_start_mcs = 0 and skips annealing
# entirely (burn_woundSteppables.py:851-854), so its day-3 origin is MCS 0.
USES_SNAPSHOT = {"A": False, "B": True}


def day_to_mcs(day, from_snapshot=False):
    """Post-burn day -> MCS, against whichever biology origin the run will actually use."""
    origin = 0 if from_snapshot else BIOLOGY_START_FRESH_MCS
    return int(origin + (float(day) - 3.0) * MCS_PER_DAY)


# Day-7/day-11 window: shorter than calibration's day-15 fit window, an SBU-discipline call
# (2026-07-29) since Morris needs ~660 runs across both screens.
DAY_EARLY = 7.0
DAY_END = 11.0


def set_days(early, end):
    """Re-point the sampling window (the smoke test shortens it)."""
    global DAY_EARLY, DAY_END
    DAY_EARLY, DAY_END = float(early), float(end)


def window_for(screen):
    """Everything a run of `screen` needs to know about time, returned BY VALUE — worker processes
    re-import this module fresh under spawn, so they must never read set_days() state themselves."""
    snap = USES_SNAPSHOT[screen]
    # +1 so the run actually reaches mcs_end (CC3D's last logged MCS is steps-1, same convention
    # as SNAPSHOT_GEN_STEPS below) — without it, metrics.py's completeness guard rejects every run.
    return {"mcs_early": day_to_mcs(DAY_EARLY, snap),
            "mcs_end": day_to_mcs(DAY_END, snap),
            "span_days": float(DAY_END) - float(DAY_EARLY),
            "run_steps": day_to_mcs(DAY_END, snap) + 1}


# --- Screen B snapshots: one per replicate seed, pinned seed->snapshot across every design row so
# an elementary effect compares two runs that share an annealed starting state. Screen A cannot use
# these — it varies the composition and wound depth that a snapshot bakes in.
SNAPSHOT_DIR = os.path.join(os.path.dirname(__file__), "snapshots")
# save_annealing_snapshot() fires inside AnnealingSteppable at _biology_true_start_mcs; +1 so the
# generating run actually reaches that MCS.
SNAPSHOT_GEN_STEPS = BIOLOGY_START_FRESH_MCS + 1


def snapshot_path(seed):
    """Path to the pinned pre-annealed snapshot for a given replicate seed (Screen B)."""
    return os.path.join(SNAPSHOT_DIR, f"screenB_seed{int(seed)}.npz")


# --- Morris design budget (SALib defaults; p/grid_jump per Morris's own recommendation). ---
NUM_LEVELS = 4
R_TRAJECTORIES = 10
N_SEEDS = 3
SEEDS = [1, 2, 3]
SAMPLE_SEED = 20260729   # must be identical in sample() and analyze() (SALib hard requirement)

# --- Applied to EVERY run in both screens. Decay mirrors calibration/config.py's 2026-07-29 lock. ---
# wound_width_pct=60 is a deliberate override for these screens, NOT Parameters.py's default of 80.
FIXED_OVERRIDES = {
    "Dcpinf": 0.0712, "Dcainf": 0.0617, "Dcpdgf": 0.0739, "Dcmmp": 0.0771,
    "wound_width_pct": 60,
}

# --- Screen A: initial conditions. 5 ILR contrasts (see ilr.py) + wound depth. ---
# Ceiling on any cell type's corner share; ilr.symmetric_bound() bisects for it. The resulting
# FLOOR (~5.3%) is emergent — on a simplex you cannot pin both ends at once.
MAX_CORNER_SHARE = 40.0
WOUND_DEPTH_BOUNDS = (20.0, 80.0)   # PLACEHOLDER, unsourced; current Parameters.py default is 50

# --- Screen B: mechanistic parameters (14). ---
# fib/mfib_ECM_secretion DROPPED (independent screening inverted the myofib>fib default);
# inh_DAMPS_ECM ADDED (gates collagen deposition near dead cells).
SCREEN_B_PARAMS = [
    "weight_m_to_m0", "weight_m0_to_m1_PI", "weight_m0_to_m1_AI",
    "weight_m1_to_m2", "weight_m1_to_m2_DAMPS",
    "weight_f_to_mf",
    "DAMPS_secretion",
    "k_max_col1", "k_max_col3", "fib_col1_frac", "myo_col1_frac", "MMP_scale",
    "inh_DAMPS_ECM",
    "monocyte_recruitment_count",
]

BOUNDS_B = {
    # The five macrophage sigmoid weights: (0,1) is a correctness constraint, not a style choice —
    # each multiplies a sigmoid in (0,1) inside proba = base + (1-base)*(weight*sigmoid(..))
    # (burn_woundSteppables.py:743-774), so weight>1 saturates the probability before the signal does.
    "weight_m_to_m0": (0.0, 1.0),
    "weight_m0_to_m1_PI": (0.0, 1.0),
    "weight_m0_to_m1_AI": (0.0, 1.0),
    "weight_m1_to_m2": (0.0, 1.0),
    "weight_m1_to_m2_DAMPS": (0.0, 1.0),
    # Keeps calibration's own tightened bound: fires 16x/day with per-firing compounding, so w>~0.05
    # drains the whole fibroblast pool in ~1 day (docs/TEST_myofib_takeover_2026-07-22.md).
    "weight_f_to_mf": (0.0, 0.1),
    # PLACEHOLDER, one order of magnitude either side of Parameters.py's own placeholder default.
    "DAMPS_secretion": (5e-5, 5e-3),
    "k_max_col1": (2e-3, 2e-1),    # PLACEHOLDER, one order of magnitude either side of Parameters.py's own placeholder default.
    "k_max_col3": (4e-3, 4e-1),    # PLACEHOLDER, one order of magnitude either side of Parameters.py's own placeholder default.
    "fib_col1_frac": (0.0, 1.0),    # a type-I fraction by definition, so [0,1] is structural
    "myo_col1_frac": (0.0, 1.0),    # same
    "MMP_scale": (2e4, 2e6),    # PLACEHOLDER, one order of magnitude either side of Parameters.py's own placeholder default.
    # Magnitude-anchored, NOT centered on Parameters.py's default of 1: inh_DAMPS_ECM is compared
    # against the raw DAMPS field (~1e-4 working magnitude), where the default of 1 never fires.
    "inh_DAMPS_ECM": (1e-5, 1e-3),
    "monocyte_recruitment_count": (2.0, 20.0),    # inherited unchanged from calibration/config.py's own FREE_PARAMS bound
}


INT_PARAMS_B = {"monocyte_recruitment_count"}
