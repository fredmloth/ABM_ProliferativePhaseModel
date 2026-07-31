#!/bin/bash
# Morris sensitivity screen on a Snellius rome node. One screen per submission.
#
# Submit from ParallelRuns/ (the parent of morris/), never from inside morris/ itself — the
# embedded Python resolves `run_one`/`morris` as siblings on sys.path via SLURM_SUBMIT_DIR.
#
# A bare `sbatch morris/morris_run.slurm` with no env vars REFUSES to run (safety gate in the
# embedded Python below) rather than silently launching the full 210/450-run design.
#
# SMOKE TEST FIRST (tiny + short: r=1, 1 seed, day-4/day-5 window):
#   sbatch --cpus-per-task=16 --time=02:00:00 \
#     --export=ALL,MORRIS_SCREEN=A,MORRIS_R=1,MORRIS_SEEDS=1,MORRIS_DAY_EARLY=4,MORRIS_DAY_END=5,MORRIS_OUT_DIR=$PWD/_morris_smoke_A morris/morris_run.slurm
#
# FULL SCREEN A (210 runs; only after the calibration matrix has finished):
#   sbatch --export=ALL,MORRIS_CONFIRM_FULL=1,MORRIS_SCREEN=A,MORRIS_OUT_DIR=$PWD/_morris_out_A,RUN_WORKROOT=$PWD/_runs_morris_A morris/morris_run.slurm
# FULL SCREEN B (450 runs):
#   sbatch --export=ALL,MORRIS_CONFIRM_FULL=1,MORRIS_SCREEN=B,MORRIS_OUT_DIR=$PWD/_morris_out_B,RUN_WORKROOT=$PWD/_runs_morris_B morris/morris_run.slurm
#
# BACKGROUND-CONTEXT OVERRIDES (MORRIS_P_PHAGO/MORRIS_AI_SCALE/MORRIS_PI_SCALE fold into
# config.py's FIXED_OVERRIDES; MORRIS_PCT_*/MORRIS_NECROTIC_HEALED set the composition used only
# by snapshot generation). See morris/submit_backgrounds.sh for the wrapping 4-job launch.
#
# SCREEN B SNAPSHOTS — must exist before any Screen B run (3 short anneals, ~15 min; run once,
# shared across all backgrounds using the `baseline` composition preset):
#   sbatch --cpus-per-task=4 --time=01:00:00 \
#     --export=ALL,MORRIS_MAKE_SNAPSHOTS=1,MORRIS_PCT_FIB=20,MORRIS_PCT_MYO=15,MORRIS_PCT_MONO=5,MORRIS_PCT_RM=5,MORRIS_PCT_M1=35,MORRIS_PCT_M2=20,MORRIS_NECROTIC_HEALED=0.15 \
#     morris/morris_run.slurm
#
# ONE BACKGROUND'S SCREEN B (450 runs; repeat per background — or just use submit_backgrounds.sh):
#   sbatch --export=ALL,MORRIS_CONFIRM_FULL=1,MORRIS_SCREEN=B,MORRIS_P_PHAGO=0.068036,MORRIS_AI_SCALE=707414.93134,MORRIS_PI_SCALE=3152998.560909,MORRIS_OUT_DIR=$PWD/_morris_out_B_rangeoff_scaleson,RUN_WORKROOT=$PWD/_runs_morris_B_rangeoff_scaleson morris/morris_run.slurm
#
#SBATCH --job-name=morris_screen
#SBATCH --partition=rome
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=128         # full rome node; 660 runs total across both screens
#SBATCH --time=24:00:00             # --time does not cost SBU; only cores x elapsed does
#SBATCH --output=slurm_logs/%x_%j.out
set -e
mkdir -p slurm_logs

export CC3D_PYTHON=${CC3D_PYTHON:-$HOME/burnwound_run/env/bin/python}
export RUN_WORKROOT=${RUN_WORKROOT:-$SLURM_SUBMIT_DIR/_runs_morris}   # PERSISTENT, never $TMPDIR
export N_WORKERS=${N_WORKERS:-128}
# keep each CC3D/FiPy run single-threaded so N_WORKERS runs do not oversubscribe the cores
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export UCX_LOG_LEVEL=error

"$CC3D_PYTHON" - <<'PY'
import os, sys
sys.path.insert(0, os.environ.get("SLURM_SUBMIT_DIR", "."))
from run_one import run_one
from morris import config as C, runner, analyze, plots, make_snapshots

# Optional background-context overrides (unset = config.py's own FIXED_OVERRIDES as-is).
# PCT_*/NECROTIC_HEALED only affect snapshot generation (Screen A always overwrites pct_* itself).
_BACKGROUND_ENV = {
    "MORRIS_P_PHAGO": "p_phago", "MORRIS_AI_SCALE": "AI_scale", "MORRIS_PI_SCALE": "PI_scale",
    "MORRIS_PCT_FIB": "pct_fib", "MORRIS_PCT_MYO": "pct_myo", "MORRIS_PCT_MONO": "pct_mono",
    "MORRIS_PCT_RM": "pct_RM", "MORRIS_PCT_M1": "pct_M1", "MORRIS_PCT_M2": "pct_M2",
    "MORRIS_NECROTIC_HEALED": "start_necrotic_healed",
}
for env_key, param_key in _BACKGROUND_ENV.items():
    if os.environ.get(env_key):
        C.FIXED_OVERRIDES[param_key] = float(os.environ[env_key])

# Snapshot-generation mode: build Screen B's per-seed annealed states, then stop.
if os.environ.get("MORRIS_MAKE_SNAPSHOTS") == "1":
    for rec in make_snapshots.generate(run_one, max_workers=len(C.SEEDS[:C.N_SEEDS])):
        print("snapshot:", rec)
    raise SystemExit(0)

# Safety gate: a bare/partial submission must never silently launch the full 210/450-run design.
is_smoke = bool(os.environ.get("MORRIS_R")) and bool(os.environ.get("MORRIS_SEEDS"))
is_confirmed_full = os.environ.get("MORRIS_CONFIRM_FULL") == "1"
if not (is_smoke or is_confirmed_full):
    print("REFUSING to run: set MORRIS_R and MORRIS_SEEDS for a smoke test, "
          "or MORRIS_CONFIRM_FULL=1 to launch the full design.")
    raise SystemExit(1)

screen = os.environ.get("MORRIS_SCREEN", "A")
r = int(os.environ["MORRIS_R"]) if os.environ.get("MORRIS_R") else None
seeds = int(os.environ["MORRIS_SEEDS"]) if os.environ.get("MORRIS_SEEDS") else None
if os.environ.get("MORRIS_DAY_EARLY") and os.environ.get("MORRIS_DAY_END"):
    C.set_days(float(os.environ["MORRIS_DAY_EARLY"]), float(os.environ["MORRIS_DAY_END"]))
out_dir = os.environ.get("MORRIS_OUT_DIR") or os.path.join(os.environ["RUN_WORKROOT"], "_morris_out")
n_workers = int(os.environ["N_WORKERS"])

print(f"morris screen={screen} r={r or C.R_TRAJECTORIES} seeds={seeds or C.N_SEEDS} "
      f"days={C.DAY_EARLY}-{C.DAY_END} steps={C.window_for(screen)['run_steps']} "
      f"snapshot={C.USES_SNAPSHOT[screen]} workers={n_workers} out={out_dir}")
res = runner.run_design(screen, run_one, out_dir, r=r, n_seeds=seeds, max_workers=n_workers)
print(f"runs: {res['n_ok']}/{res['n_total']} succeeded -> {res['runs_csv']}")
if res["n_ok"] == res["n_total"]:
    print("indices:", analyze.analyze_screen(screen, out_dir))
    print("plots:", plots.render_all(out_dir, screen))
else:
    print("SKIPPING analysis — Morris needs every design row; re-run the failures first.")
PY
