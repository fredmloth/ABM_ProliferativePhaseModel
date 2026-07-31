#!/bin/bash
# Locked-parameter-set ensemble + composition-scenario runs: 20 runs total (8 ensemble seeds +
# 4 scenarios x 3 seeds), one wave at N_WORKERS=20. Runs fresh annealing (see verify_locked_runs.py).
#
# Run on Snellius from ParallelRuns/:
#   bash submit_locked_runs.sh
set -e
cd "$(dirname "$0")"

export CC3D_PYTHON=${CC3D_PYTHON:-$HOME/burnwound_run/env/bin/python}
export N_WORKERS=20
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export RUN_WORKROOT=$PWD/_runs_locked

sbatch --job-name=locked_runs --cpus-per-task=24 --time=05:00:00 --export=ALL \
    --wrap="$CC3D_PYTHON verify_locked_runs.py"
