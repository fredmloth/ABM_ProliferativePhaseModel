#!/bin/bash
# CMA-ES calibration run on a single Snellius rome node (32 cores covers popsize*N_SEEDS per
# generation; CMA-ES's ask/tell cycle is sequential across generations).
#
# FULL RUN (defaults: popsize=CMA default, 30 generations, 3 seeds, day-15 window):
#   sbatch calibration_run.slurm
# TINY SMOKE TEST (verify the pipeline runs before committing real SBUs):
#   sbatch --cpus-per-task=2 --time=00:45:00 \
#     --export=ALL,CALIB_POPSIZE=2,CALIB_GENERATIONS=1,CALIB_SEEDS=1 calibration_run.slurm
# ALTERNATE INITIAL COMPOSITION (unset CALIB_PCT_*/CALIB_NECROTIC_HEALED vars fall back to
# Parameters.py's own baseline):
#   sbatch --export=ALL,CALIB_PCT_FIB=18,CALIB_PCT_M1=10,CALIB_PCT_M2=15 calibration_run.slurm
# ALTERNATE RANGE-PENALTY WEIGHTS (set both 0 to disable the range-penalty term entirely):
#   sbatch --export=ALL,CALIB_W_RANGE_MAC=5.0,CALIB_W_RANGE_MYO=2.5 calibration_run.slurm
# INCLUDE AI_scale/PI_scale AS FREE PARAMS TOO (separate comparison batch, not the default):
#   sbatch --export=ALL,CALIB_INCLUDE_SCALES=1 calibration_run.slurm
# RUNNING SEVERAL VARIANTS CONCURRENTLY (distinct RUN_WORKROOT + CALIB_OUT_DIR per job):
#   sbatch --export=ALL,CALIB_W_RANGE_MAC=0,CALIB_W_RANGE_MYO=0,RUN_WORKROOT=$PWD/_runs_rangeoff,CALIB_OUT_DIR=$PWD/_calib_out_rangeoff calibration_run.slurm
# FIX p_phago AND SEARCH FOUR TUNABLE LIFESPANS instead (8->11 free params, budget more time):
#   sbatch --time=14:00:00 --export=ALL,CALIB_FIX_P_PHAGO=0.016,CALIB_INCLUDE_LIFESPANS=1,RUN_WORKROOT=$PWD/_runs_lifespans,CALIB_OUT_DIR=$PWD/_calib_out_lifespans calibration_run.slurm
#
#SBATCH --job-name=calibration_run
#SBATCH --partition=rome
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32          # 1/4 rome node = 32 cores = 32 SBU/hr; d<=10 gives <=30 evals/gen
#SBATCH --time=20:00:00             # generous for the full 30-gen run (~12h estimated); --time doesn't
                                    # cost SBU (Rule 4) — smoke test should override with a short --time
#SBATCH --output=slurm_logs/%x_%j.out
set -e
mkdir -p slurm_logs

export CC3D_PYTHON=${CC3D_PYTHON:-$HOME/burnwound_run/env/bin/python}
export RUN_WORKROOT=${RUN_WORKROOT:-$SLURM_SUBMIT_DIR/_runs}  # PERSISTENT (NOT $TMPDIR — node-local,
                                    # wiped at job end, which would delete ensemble.csv/Results)
export N_WORKERS=${N_WORKERS:-32}
# N_WORKERS x OMP_NUM_THREADS must not exceed --cpus-per-task; BLAS stays single-threaded regardless
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1} OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
echo "N_WORKERS=$N_WORKERS OMP_NUM_THREADS=$OMP_NUM_THREADS"
export UCX_LOG_LEVEL=error

"$CC3D_PYTHON" - <<'PY'
import os, sys
sys.path.insert(0, os.environ.get("SLURM_SUBMIT_DIR", "."))
from run_one import run_one
from calibration import config as C, driver

# Optional overrides (unset = use calibration/config.py's real production defaults).
popsize = os.environ.get("CALIB_POPSIZE")
popsize = int(popsize) if popsize else None
if os.environ.get("CALIB_GENERATIONS"):
    C.MAX_GENERATIONS = int(os.environ["CALIB_GENERATIONS"])
if os.environ.get("CALIB_SEEDS"):
    C.N_SEEDS = int(os.environ["CALIB_SEEDS"])
if os.environ.get("CALIB_STEPS"):
    C.RUN_STEPS = int(os.environ["CALIB_STEPS"])
n_workers = int(os.environ["N_WORKERS"])

# Optional initial-composition overrides (unset = use Parameters.py's own baseline, 2026-07-24
# literature-plausible values). Explicit per-submission env vars, not a preset name, so the exact
# numbers used are always visible in the sbatch --export= line itself.
_CELL_INIT_ENV = {
    "CALIB_PCT_FIB": "pct_fib", "CALIB_PCT_MYO": "pct_myo", "CALIB_PCT_MONO": "pct_mono",
    "CALIB_PCT_RM": "pct_RM", "CALIB_PCT_M1": "pct_M1", "CALIB_PCT_M2": "pct_M2",
    "CALIB_NECROTIC_HEALED": "start_necrotic_healed",
}
for env_key, param_key in _CELL_INIT_ENV.items():
    if os.environ.get(env_key):
        C.FIXED_OVERRIDES[param_key] = float(os.environ[env_key])

# Optional range-penalty weight overrides (2026-07-29; unset = config.py's own placeholder defaults,
# W_RANGE_MAC=0.5/W_RANGE_MYO=0.25/W_RANGE_WIDTH=0.25). Same explicit-env-var convention as
# _CELL_INIT_ENV above — set all three to 0 to disable the range-penalty term entirely, as an A/B
# baseline against the pointwise-only objective.
if os.environ.get("CALIB_W_RANGE_MAC"):
    C.W_RANGE_MAC = float(os.environ["CALIB_W_RANGE_MAC"])
if os.environ.get("CALIB_W_RANGE_MYO"):
    C.W_RANGE_MYO = float(os.environ["CALIB_W_RANGE_MYO"])
if os.environ.get("CALIB_W_RANGE_WIDTH"):
    C.W_RANGE_WIDTH = float(os.environ["CALIB_W_RANGE_WIDTH"])

# Include AI_scale/PI_scale as free params too (2026-07-29; default = excluded, using Parameters.py's
# magnitude-anchored values as-is). User wants this as a distinct comparison batch against the default
# (magnitude-anchored-and-fixed) run, not folded into it.
if os.environ.get("CALIB_INCLUDE_SCALES") == "1":
    C.FREE_PARAMS = C.FREE_PARAMS + ["AI_scale", "PI_scale"]

# Fix p_phago at a given value instead of searching it (2026-07-30, user call): removes it from
# FREE_PARAMS and pins it via FIXED_OVERRIDES. Distinct from CALIB_PCT_*-style overrides above because
# it must also mutate FREE_PARAMS, not just FIXED_OVERRIDES.
if os.environ.get("CALIB_FIX_P_PHAGO"):
    C.FREE_PARAMS = [p for p in C.FREE_PARAMS if p != "p_phago"]
    C.FIXED_OVERRIDES["p_phago"] = float(os.environ["CALIB_FIX_P_PHAGO"])

# Search fib/myofib/M1/M2 lifespans too (2026-07-30, user call): four independent new free params,
# bounds defined in config.py's BOUNDS (derived from mcs_per_day, not hardcoded here).
if os.environ.get("CALIB_INCLUDE_LIFESPANS") == "1":
    C.FREE_PARAMS = C.FREE_PARAMS + ["lifespanFib", "lifespanMyo", "lifespanM1", "lifespanM2"]

# Fix arbitrary parameters at given values and drop them from the search (2026-07-30): comma-separated
# name=value pairs. Used to condition the lifespan search on the 18-matrix winner's calibrated weights.
if os.environ.get("CALIB_FIX_PARAMS"):
    for kv in os.environ["CALIB_FIX_PARAMS"].split(","):
        k, v = kv.split("=")
        C.FREE_PARAMS = [p for p in C.FREE_PARAMS if p != k]
        C.FIXED_OVERRIDES[k] = int(float(v)) if k in C.INT_PARAMS else float(v)

# Start from an annealed snapshot instead of re-annealing every run (2026-07-30). The snapshot gate in
# burn_woundSteppables.py:852 sets _biology_start_mcs=0, so objective._mcs_to_day's offset and the run
# length must both drop the pre-biology window or every fitted point shifts by 1.4 days.
if os.environ.get("CALIB_SNAPSHOT"):
    C.FIXED_OVERRIDES["annealing_snapshot_path"] = os.environ["CALIB_SNAPSHOT"]
    C.BIOLOGY_START_MCS = 0
    C.RUN_STEPS = 12 * C.MCS_PER_DAY

print(f"calibration run: popsize={popsize or 'CMA default'} seeds={C.N_SEEDS} "
      f"generations={C.MAX_GENERATIONS} steps={C.RUN_STEPS} workers={n_workers}")
# CALIB_OUT_DIR lets a second concurrent job (e.g. a parallel fib-check) write its ensemble.csv to a
# distinct dir — pair it with a distinct RUN_WORKROOT so the two jobs don't share run dirs OR the log.
out_dir = os.environ.get("CALIB_OUT_DIR") or os.path.join(
    os.environ["RUN_WORKROOT"], "..", "calibration", "_calib_out")
res = driver.run_calibration(run_one_fn=run_one, max_workers=n_workers, popsize=popsize,
                              out_dir=out_dir)
print("best fitness:", res["best_fitness"])
print("best params:", res["best_params"])
print("ensemble:", res["ensemble_csv"])
PY
