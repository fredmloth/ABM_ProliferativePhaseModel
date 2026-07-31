"""Digitized calibration targets — copied from docs/calibration_targets.md (canonical).
All arrays are peak-normalized (fit shapes, not magnitudes). Day-15 fit window."""
import numpy as np

# --- Term 2: Total macrophage (Lateef F4/80+/mm²). Fit days 3,7,10,14. Peak = day 7. ---
MAC_DAYS = np.array([3.0, 7.0, 10.0, 14.0])
_MAC_RAW     = np.array([182403.0, 714478.0, 709099.0, 628870.0])
_MAC_SEM_RAW = np.array([ 88836.0, 143016.0,  70855.0, 104558.0])   # SEM (converted)
_MAC_PEAK = _MAC_RAW.max()                                          # 714478 (day 7)
MAC_NORM     = _MAC_RAW / _MAC_PEAK
MAC_SEM_NORM = np.maximum(_MAC_SEM_RAW / _MAC_PEAK, 0.01)

# --- Term 1: Myofibroblast (Chen α-SMA+ %). Fit days 3,7,15. Both regions ÷ MARGINAL day-15 peak. ---
MYO_DAYS = np.array([3.0, 7.0, 15.0])
_MYO_MARG_RAW = np.array([4.85, 16.37, 46.73])
_MYO_MID_RAW  = np.array([0.71,  0.80,  6.93])
_MYO_MARG_SD  = np.array([2.40,  3.99,  7.03])
_MYO_MID_SD   = np.array([0.00,  0.59,  1.21])
_MYO_PEAK = _MYO_MARG_RAW.max()          # 46.73 (marginal day 15) — shared denominator
_SQRT3 = np.sqrt(3.0)                     # n=3 → SEM = SD/√3
MYO_MARG_NORM     = _MYO_MARG_RAW / _MYO_PEAK
MYO_MID_NORM      = _MYO_MID_RAW  / _MYO_PEAK
MYO_MARG_SEM_NORM = np.maximum((_MYO_MARG_SD / _SQRT3) / _MYO_PEAK, 0.01)
MYO_MID_SEM_NORM  = np.maximum((_MYO_MID_SD  / _SQRT3) / _MYO_PEAK, 0.01)

# --- Term 3: Necrotic-zone width (Lateef, midpoint cross-section burn width, mm). Fit days 3,7,10. ---
# Day 14 excluded: burn width rises 3.1 -> 3.3 mm, attributed to burn deepening, which the model has
# no mechanism for. Normalized to day 3, which is the model's own biology start.
WIDTH_DAYS = np.array([3.0, 7.0, 10.0])
_WIDTH_RAW = np.array([6.9, 5.2, 3.1])
_WIDTH_PEAK = _WIDTH_RAW.max()                        # 6.9 (day 3)
WIDTH_NORM = _WIDTH_RAW / _WIDTH_PEAK                 # 1.000, 0.754, 0.449
WIDTH_SEM_NORM = np.full(WIDTH_DAYS.shape, 0.10)      # flat: no SEM reported for burn width
