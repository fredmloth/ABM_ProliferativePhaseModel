#!/bin/bash
# Locked-parameter-set lattice snapshot capture: one run, 23 snapshots (every 0.5 days, day 3-14).
# Runs fresh annealing at a shortened budget (see verify_locked_lattice.py's module docstring).
#
# Run on Snellius from ParallelRuns/:
#   bash submit_locked_lattice.sh
set -e
cd "$(dirname "$0")"

export CC3D_PYTHON=${CC3D_PYTHON:-$HOME/burnwound_run/env/bin/python}
export RUN_WORKROOT=$PWD/_runs_locked_lattice

sbatch --job-name=locked_lattice --cpus-per-task=4 --time=03:30:00 --export=ALL \
    --wrap="$CC3D_PYTHON verify_locked_lattice.py"
