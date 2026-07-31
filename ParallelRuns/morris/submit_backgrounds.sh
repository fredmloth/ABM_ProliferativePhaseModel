#!/bin/bash
# Submits Screen B (450 runs each) for 4 background contexts: p_phago/AI_scale/PI_scale taken from
# 4 calibration-matrix winners that all share the `baseline` composition preset.
#
# PREREQUISITE — run once, before this script, from ~/burnwound_run/ParallelRuns:
#   sbatch --cpus-per-task=4 --time=01:00:00 \
#     --export=ALL,MORRIS_MAKE_SNAPSHOTS=1,MORRIS_PCT_FIB=20,MORRIS_PCT_MYO=15,MORRIS_PCT_MONO=5,MORRIS_PCT_RM=5,MORRIS_PCT_M1=35,MORRIS_PCT_M2=20,MORRIS_NECROTIC_HEALED=0.15 \
#     morris/morris_run.slurm
# All 4 backgrounds below share that one snapshot set.
#
# Run this script itself from ~/burnwound_run/ParallelRuns on Snellius:
#   bash morris/submit_backgrounds.sh
set -e

# label -> "p_phago,AI_scale,PI_scale" (AI_scale/PI_scale blank = leave at Parameters.py's own
# default 1e5/1e6, matching the "scale off" calibration runs that never searched them).
declare -A BACKGROUNDS=(
  [rangeoff_scalesoff]="0.032864,,"
  [rangeoff_scaleson]="0.068036,707414.93134,3152998.560909"
  [rangebase_scalesoff]="0.041174,,"
  [rangebase_scaleson]="0.046541,219894.292464,3588332.425309"
)

n=0
for label in "${!BACKGROUNDS[@]}"; do
  IFS=',' read -r p_phago ai_scale pi_scale <<< "${BACKGROUNDS[$label]}"
  export_vars="ALL,MORRIS_CONFIRM_FULL=1,MORRIS_SCREEN=B,MORRIS_P_PHAGO=${p_phago}"
  [ -n "$ai_scale" ] && export_vars="${export_vars},MORRIS_AI_SCALE=${ai_scale}"
  [ -n "$pi_scale" ] && export_vars="${export_vars},MORRIS_PI_SCALE=${pi_scale}"
  export_vars="${export_vars},MORRIS_OUT_DIR=$PWD/_morris_out_B_${label},RUN_WORKROOT=$PWD/_runs_morris_B_${label}"
  sbatch --job-name=morrisB_${label} --export=${export_vars} morris/morris_run.slurm
  n=$((n+1))
done
echo "submitted $n Screen-B background jobs"
