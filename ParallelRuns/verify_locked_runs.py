"""Locked-parameter-set verification runs.

Two batches, both fixed at the LOCKED parameter set (rangebase_scalesoff_late
gen7/cand4):

  1. ensemble: N_ENSEMBLE_SEEDS independent seeds, same composition (late) - gives a
     real multi-seed spread for the locked model's population/field trajectories.
  2. scenarios: SCENARIOS x N_SCENARIO_SEEDS - same composition-redistribution idea as
     verify_composition_scenarios.py (fib/myo pair or M1/M2 pair, total occupied fraction
     held fixed), but anchored on the locked params, not the abandoned fibsource variant.

Runs FRESH annealing (no annealing_snapshot_path) at a SHORTENED pre-biology timing budget
(establishment_mcs=250, annealing_mcs=250, field_settle_mcs=2300 -> _biology_start_mcs=3000,
vs. the full-anneal 18-matrix runs' ~4700) with the LATE composition preset (pct_fib=35 etc,
ParallelRuns/calibration/submit_matrix.sh's COMP_PRESETS["late"]) - the composition that
actually produced the locked weights. Composition can only be varied under fresh annealing:
annealing_snapshot_path bypasses the pct_* cell-placement code entirely (WoundSteppable.start()
returns right after loading the snapshot's fixed cell_types array). day = 3.0 + (mcs - 3000)/3200
for these runs - NOT the old snapshot mapping (day = 3.0 + mcs/3200) and NOT the full-anneal
18-matrix mapping (~4700 offset) - do not mix mcs_to_day formulas when plotting.

All runs write full CSVs (cell_counts, field_means, myofib_regions, ecm_coverage,
events_cumulative) - unlike the calibration matrix timeseries dump, this batch keeps field data.

Run on Snellius from ParallelRuns/ (parallel across all workers in one job):
    CC3D_PYTHON=... python verify_locked_runs.py
"""
import json
import os
import shutil
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed

from run_one import run_one

REPO = Path(__file__).resolve().parent.parent
OUT_DIR = Path(__file__).resolve().parent / "locked_runs_results"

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
# Decay constants (matches ParallelRuns/calibration/config.py's own FIXED_OVERRIDES exactly) -
# the values the calibration matrix that produced the locked parameter set actually ran with.
FIXED_OVERRIDES = {"Dcpinf": 0.0712, "Dcainf": 0.0617, "Dcpdgf": 0.0739, "Dcmmp": 0.0771}

# The late composition preset (submit_matrix.sh's COMP_PRESETS["late"]) - what actually
# produced LOCKED_PARAMS via the rangebase_scalesoff_late calibration cell.
LATE_COMP = {"pct_fib": 35, "pct_myo": 20, "pct_mono": 2, "pct_RM": 5,
             "pct_M1": 15, "pct_M2": 25, "start_necrotic_healed": 0.20}

# Shortened pre-biology timing so fresh annealing (required now that composition must vary)
# stays cheap. _biology_start_mcs = 250+250+2300+field_relax_mcs(200, unchanged) = 3000.
ANNEALING_OVERRIDES = {"establishment_mcs": 250, "annealing_mcs": 250,
                        "annealing_total_mcs": 500, "field_settle_mcs": 2300}

# 3000 (new _biology_start_mcs) + 12 days * mcs_per_day(3200) -> post-burn day 15.
RUN_STEPS = 41400

# Env-overridable so a later "we have time, add more" pass just bumps the count and
# reruns the same command - _already_done() skips whatever's already completed.
N_ENSEMBLE_SEEDS = int(os.environ.get("N_ENSEMBLE_SEEDS", "8"))
N_SCENARIO_SEEDS = int(os.environ.get("N_SCENARIO_SEEDS", "3"))

# Composition-redistribution scenarios: hold the total occupied fraction fixed and
# redistribute only within the fib/myo pair or M1/M2 pair, at the same skew ratio LATE_COMP
# uses. No "late" entry here - the 8-seed ensemble batch above already IS late composition.
SCENARIOS = {
    "fib_high": {"pct_fib": 47.14, "pct_myo": 7.86},
    "myo_high": {"pct_fib": 7.86, "pct_myo": 47.14},
    "m1_high": {"pct_M1": 32.73, "pct_M2": 7.27},
    "m2_high": {"pct_M1": 7.27, "pct_M2": 32.73},
}

KEEP_FILES = ["cell_counts.csv", "field_means.csv", "myofib_regions.csv",
              "ecm_coverage.csv", "events_cumulative.csv", "field_max.csv"]


def _overrides(seed, comp_overrides=None):
    ov = {**LOCKED_PARAMS, **FIXED_OVERRIDES, **ANNEALING_OVERRIDES, **LATE_COMP,
          **(comp_overrides or {}), "seed": seed, "steps": RUN_STEPS}
    return ov


def _already_done(run_id):
    """So a later 'we have time, add more seeds' re-run only executes the NEW seeds -
    bump N_ENSEMBLE_SEEDS/N_SCENARIO_SEEDS and rerun the same command."""
    info = OUT_DIR / run_id / "run_info.json"
    if not info.exists():
        return False
    try:
        return json.loads(info.read_text()).get("returncode") == 0
    except (json.JSONDecodeError, OSError):
        return False


def _run_and_collect(run_id, overrides):
    r = run_one(overrides, run_id, keep=False)
    dest = OUT_DIR / run_id
    dest.mkdir(parents=True, exist_ok=True)
    ok = r.get("returncode") == 0
    if ok:
        results_dir = Path(r["results_dir"])
        run_dirs = sorted((results_dir / "runs").glob("*"))
        if run_dirs:
            src_dir = run_dirs[-1]
            for fname in KEEP_FILES:
                src = src_dir / fname
                if src.exists():
                    shutil.copy2(src, dest / fname)
    (dest / "run_info.json").write_text(json.dumps(
        {"run_id": run_id, "returncode": r.get("returncode"), "overrides": overrides}, indent=2))
    return run_id, ok


def build_jobs():
    jobs = {}
    skipped = 0
    for seed in range(1, N_ENSEMBLE_SEEDS + 1):
        run_id = f"ensemble_s{seed}"
        if _already_done(run_id):
            skipped += 1
            continue
        jobs[run_id] = _overrides(seed)
    for label, comp in SCENARIOS.items():
        for seed in range(1, N_SCENARIO_SEEDS + 1):
            run_id = f"scenario_{label}_s{seed}"
            if _already_done(run_id):
                skipped += 1
                continue
            jobs[run_id] = _overrides(seed, comp)
    if skipped:
        print(f"skipping {skipped} already-completed run(s)")
    return jobs


if __name__ == "__main__":
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    jobs = build_jobs()
    n_workers = int(os.environ.get("N_WORKERS", "8"))
    print(f"{len(jobs)} runs, {n_workers} workers")

    ok_count = 0
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        futures = {ex.submit(_run_and_collect, run_id, ov): run_id
                   for run_id, ov in jobs.items()}
        for fut in as_completed(futures):
            run_id, ok = fut.result()
            ok_count += ok
            print(f"{'OK' if ok else 'FAIL'}: {run_id}")

    print(f"done: {ok_count}/{len(jobs)} succeeded")
