#!/bin/bash
# Parallelization speedup benchmark on a Snellius rome node — sweeps CC3D's own NumberOfProcessors
# (Potts kernel) x the FiPy MPI solver's n_solver_procs on the current production 200x200 snapshot.
#
# Submit from ParallelRuns/ (the parent of parallelization_benchmark/), never from inside it — the
# embedded Python resolves run_one/benchmark_run as siblings on sys.path via SLURM_SUBMIT_DIR.
# Combos run STRICTLY SEQUENTIALLY in one job — concurrent combos would contend for cores and
# corrupt the timing measurements.
#
# SMOKE TEST FIRST (2 processor values, steps=50, 1 repeat). List-valued vars must be prefix-exported
# onto the sbatch command itself, not inside --export=ALL,VAR=1,2 (that truncates at the comma), and
# --export=ALL must be given explicitly (Snellius doesn't auto-forward a bare `VAR=.. sbatch ...`):
#   BENCH_PROC_VALUES=1,2 BENCH_SOLVER_PROC_VALUES=1,2 BENCH_STEPS=50 BENCH_REPEATS=1 \
#     sbatch --export=ALL --cpus-per-task=4 --time=00:30:00 parallelization_benchmark/benchmark_run.slurm
#
# FULL SWEEP (30 combos x 2 repeats = 60 runs, default proc/solver-proc values 1,2,4,8,16):
#   sbatch parallelization_benchmark/benchmark_run.slurm
#
#SBATCH --job-name=parallel_benchmark
#SBATCH --partition=rome
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32          # both axes can be live at once (up to 16 Potts/OMP threads +
                                    # 16 MPI ranks when the solver fires) = 32; matches
                                    # calibration_run.slurm's convention
#SBATCH --time=06:00:00             # generous: 60 sequential runs incl. MPI-spawn overhead at
                                    # n_solver_procs=16; --time does not cost SBU, only cores x elapsed
#SBATCH --output=slurm_logs/%x_%j.out
set -e
mkdir -p slurm_logs

export CC3D_PYTHON=${CC3D_PYTHON:-$HOME/burnwound_run/env/bin/python}
export PATH="$(dirname "$CC3D_PYTHON"):$PATH"
export RUN_WORKROOT=${RUN_WORKROOT:-$SLURM_SUBMIT_DIR/_runs_benchmark}   # PERSISTENT, never $TMPDIR
export BENCH_SNAPSHOT=${BENCH_SNAPSHOT:-$SLURM_SUBMIT_DIR/../Model/Simulation/annealing_snapshot.npz}
export BENCH_OUT=${BENCH_OUT:-$SLURM_SUBMIT_DIR/parallelization_benchmark/parallelization_benchmark.csv}
# Deliberately NOT thread-pinning: this script runs one combo at a time, and pinning OMP
# threads to 1 would flatten the NumberOfProcessors axis this benchmark measures.
export UCX_LOG_LEVEL=error

"$CC3D_PYTHON" - <<'PY'
import os, sys
submit_dir = os.environ.get("SLURM_SUBMIT_DIR", ".")
sys.path.insert(0, submit_dir)
sys.path.insert(0, os.path.join(submit_dir, "parallelization_benchmark"))
from run_one import run_one
from benchmark_run import run_benchmark, PROC_VALUES, SOLVER_PROC_VALUES, REPEATS, STEPS, SNAPSHOT

print(f"parallelization benchmark: proc_values={PROC_VALUES} solver_proc_values={SOLVER_PROC_VALUES} "
      f"repeats={REPEATS} steps={STEPS} snapshot={SNAPSHOT} out={os.environ['BENCH_OUT']}")
res = run_benchmark(run_one, os.environ["BENCH_OUT"])
print(f"done: {res['n_ok']}/{res['n_total']} succeeded -> {res['csv']}")
PY
