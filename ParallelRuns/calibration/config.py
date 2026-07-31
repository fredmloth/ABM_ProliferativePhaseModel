"""Calibration run configuration: free/fixed parameters, search bounds, and objective weights."""
import os
import sys

_REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
# Import the model's Parameters (constants only) for the time mapping, so it can't drift.
sys.path.insert(0, os.path.join(_REPO, "Model", "Simulation"))
import Parameters as _P  # noqa: E402

# FREE_PARAMS: sigmoid differentiation weights, monocyte_recruitment_count, and p_phago. AI_scale/
# PI_scale default out (Parameters.py's magnitude-anchored values are used instead); see
# calibration_run.slurm's CALIB_INCLUDE_SCALES=1 for a separate comparison batch that includes them.
FREE_PARAMS = ["weight_m_to_m0", "weight_m0_to_m1_PI", "weight_m0_to_m1_AI", "weight_m1_to_m2",
               "weight_m1_to_m2_DAMPS", "weight_f_to_mf", "monocyte_recruitment_count", "p_phago"]

BOUNDS = {
    # Sigmoid differentiation weights, bounded [0,1]: each multiplies a sigmoid(...) inside a
    # probability formula (burn_woundSteppables.py), so weight > 1.0 alone saturates it (degenerate).
    "weight_m_to_m0":              (0.0, 1.0),
    "weight_m0_to_m1_PI":          (0.0, 1.0),
    "weight_m0_to_m1_AI":          (0.0, 1.0),
    "weight_m1_to_m2":             (0.0, 1.0),
    "weight_m1_to_m2_DAMPS":       (0.0, 1.0),
    "weight_f_to_mf":              (0.0, 0.1),   # TIGHTENED from (0,1): fires 16x/day, so w>~0.05
                                                  # wipes out the fibroblast pool in ~1 day, faster
                                                  # than proliferation can refill it.
    "monocyte_recruitment_count":  (2.0, 20.0),
    "p_phago":                     (0.0, 0.1),   # ~6x headroom above the 0.016 derived estimate;
                                                  # no empirical bound to anchor tighter.
    # AI_scale/PI_scale: not in FREE_PARAMS by default, defined here for the CALIB_INCLUDE_SCALES=1
    # comparison batch. One order of magnitude either side of Parameters.py's anchored value.
    "AI_scale":                    (1e4, 1e6),
    "PI_scale":                    (1e5, 1e7),
    # lifespanFib/Myo/M1/M2: not in FREE_PARAMS by default, defined here for the
    # CALIB_INCLUDE_LIFESPANS=1 comparison batch. Bound = [6,15] simulated days (short-lived to
    # effectively-immortal over the 12-day run window), one independent value per cell type.
    "lifespanFib":                 (6 * _P.mcs_per_day, 15 * _P.mcs_per_day),
    "lifespanMyo":                 (6 * _P.mcs_per_day, 15 * _P.mcs_per_day),
    "lifespanM1":                  (6 * _P.mcs_per_day, 15 * _P.mcs_per_day),
    "lifespanM2":                  (6 * _P.mcs_per_day, 15 * _P.mcs_per_day),
}

INT_PARAMS = {"monocyte_recruitment_count", "lifespanFib", "lifespanMyo", "lifespanM1", "lifespanM2"}

# Applied to EVERY run. Mirrors Model/Simulation/Parameters.py's own Dc* values; keep in sync.
FIXED_OVERRIDES = {
    "Dcpinf": 0.0712, "Dcainf": 0.0617, "Dcpdgf": 0.0739, "Dcmmp": 0.0771,
}

# Objective term weights (myofib down-weighted — speculative region geometry).
W_MAC = 1.0
W_MYO = 0.5

# Dynamic-range penalty weights (see objective.py's _log_range_penalty()); half their pointwise
# counterparts so the shape terms still lead the search. PLACEHOLDER, deferred for later tuning.
W_RANGE_MAC = 0.5
W_RANGE_MYO = 0.25

# Necrotic-zone width term (2026-07-30, user call: weight 0.5 with range penalty). Matches W_MYO
# because it is likewise 3 points with no reported SEM; its range weight is half, per W_RANGE_MYO's
# convention. Target fold-ratio is 6.9/3.1 = 2.226, so a flat width curve pays 0.25*0.640 = 0.160.
W_WIDTH = 0.5
W_RANGE_WIDTH = 0.25

# Time mapping — read from the model Parameters so it stays in sync.
BIOLOGY_START_MCS = int(_P.annealing_total_mcs + _P.field_settle_mcs)
MCS_PER_DAY = int(_P.mcs_per_day)
RUN_STEPS = BIOLOGY_START_MCS + 12 * MCS_PER_DAY  # post-burn day 15

# Search settings.
N_SEEDS = 3
SEEDS = [1, 2, 3]
CMA_SIGMA0 = 0.25          # initial step in normalized [0,1] space
MAX_GENERATIONS = 30
