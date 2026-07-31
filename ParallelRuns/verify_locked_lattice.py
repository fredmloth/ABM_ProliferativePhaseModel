"""Locked-parameter-set lattice snapshots: captures the full spatial state
(cell types/positions + all field arrays) at every 0.5 days from day 3 to day 14 (23
snapshots), via LatticeSnapshotSteppable + save_annealing_snapshot's out_path parameter
(Model/Simulation/burn_woundSteppables.py) - fractional days work natively (int(round(...))
target-MCS computation, `day{day:g}` filenames). One seed - this is for visualization, not
statistics, so no need for a multi-seed spread.

Runs FRESH annealing (no annealing_snapshot_path) at the same shortened pre-biology timing
budget as verify_locked_runs.py (_biology_start_mcs=3000) with the LATE composition preset -
see that file's module docstring for why. LATTICE_DAYS is unaffected since
LatticeSnapshotSteppable fires on `day`, not raw mcs (day = 3.0 + (mcs-3000)/3200 here).

Feeds: E4 spatial heatmaps and the collagen I/III ratio map (thesis_figures/E/).

Run on Snellius from ParallelRuns/:
    CC3D_PYTHON=... python verify_locked_lattice.py
"""
import json
from pathlib import Path

from run_one import run_one

REPO = Path(__file__).resolve().parent.parent
OUT_DIR = Path(__file__).resolve().parent / "locked_lattice_results"

LOCKED_PARAMS = {
    "weight_m_to_m0": 0.843953,
    "weight_m0_to_m1_PI": 0.973799,
    "weight_m0_to_m1_AI": 0.396256,
    "weight_m1_to_m2": 0.904181,
    "weight_m1_to_m2_DAMPS": 0.103598,
    "weight_f_to_mf": 0.080372,
    "monocyte_recruitment_count": 11,
    "p_phago": 0.062669,
}
# Decay constants (matches calibration/config.py exactly).
FIXED_OVERRIDES = {"Dcpinf": 0.0712, "Dcainf": 0.0617, "Dcpdgf": 0.0739, "Dcmmp": 0.0771}

# The late composition preset (submit_matrix.sh's COMP_PRESETS["late"]) - what actually
# produced LOCKED_PARAMS via the rangebase_scalesoff_late calibration cell.
LATE_COMP = {"pct_fib": 35, "pct_myo": 20, "pct_mono": 2, "pct_RM": 5,
             "pct_M1": 15, "pct_M2": 25, "start_necrotic_healed": 0.20}

# Shortened pre-biology timing - see verify_locked_runs.py's module docstring for the
# derivation. _biology_start_mcs = 250+250+2300+200 = 3000.
ANNEALING_OVERRIDES = {"establishment_mcs": 250, "annealing_mcs": 250,
                        "annealing_total_mcs": 500, "field_settle_mcs": 2300}

RUN_STEPS = 41400  # 3000 (new _biology_start_mcs) + 12 days * mcs_per_day(3200) -> day 15
SEED = 1
LATTICE_DAYS = [3 + 0.5 * i for i in range(23)]  # 3, 3.5, 4, ..., 14

if __name__ == "__main__":
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    overrides = {
        **LOCKED_PARAMS, **FIXED_OVERRIDES, **ANNEALING_OVERRIDES, **LATE_COMP,
        "seed": SEED, "steps": RUN_STEPS,
        "lattice_snapshot_days": LATTICE_DAYS,
        "lattice_snapshot_dir": str(OUT_DIR),
    }
    run_id = "locked_lattice"
    print(f"running: days={LATTICE_DAYS} -> {OUT_DIR}")
    r = run_one(overrides, run_id, keep=False)
    (OUT_DIR / "run_info.json").write_text(json.dumps(
        {"run_id": run_id, "returncode": r.get("returncode"), "overrides": overrides}, indent=2))
    print(f"returncode={r.get('returncode')}")
    for day in LATTICE_DAYS:
        p = OUT_DIR / f"lattice_day{day:g}.npz"
        print(f"  day{day:g}: {'OK' if p.exists() else 'MISSING'} {p}")
