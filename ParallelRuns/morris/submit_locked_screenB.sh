#!/bin/bash
# Morris Screen B, r=15, anchored on the LOCKED parameter set: rangebase_scalesoff_late, gen7/cand4.
# Reuses the existing baseline-composition Screen B snapshot set (morris/snapshots/screenB_seed*.npz).
# p_phago=0.062669 is the LOCKED candidate's own value; AI_scale/PI_scale stay at Parameters.py's
# defaults (the locked candidate came from a "scalesoff" cell, which never searched them).
#
# Run on Snellius from ParallelRuns/:
#   bash morris/submit_locked_screenB.sh
set -e
cd "$(dirname "$0")/.."   # ParallelRuns/

export MORRIS_CONFIRM_FULL=1
export MORRIS_SCREEN=B
export MORRIS_R=15
export MORRIS_P_PHAGO=0.062669
export MORRIS_OUT_DIR=$PWD/_morris_out_B_locked
export RUN_WORKROOT=$PWD/_runs_morris_B_locked

echo "Submitting Morris Screen B (locked background) with:"
echo "  MORRIS_R=$MORRIS_R  MORRIS_P_PHAGO=$MORRIS_P_PHAGO"
echo "  MORRIS_OUT_DIR=$MORRIS_OUT_DIR"

sbatch --job-name=morrisB_locked --export=ALL morris/morris_run.slurm
