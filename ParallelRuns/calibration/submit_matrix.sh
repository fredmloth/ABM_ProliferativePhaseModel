#!/bin/bash
# Submits the full 3(range-weight)x2(scale-inclusion)x3(composition) = 18-run calibration matrix.
# Run from ~/burnwound_run/ParallelRuns on Snellius.
#
# SMOKE MODE (default): tiny settings (popsize=2, 1 generation, 1 seed) — confirms all 18 configs
# run without crashing before committing real SBU.
#   bash calibration/submit_matrix.sh
# FULL MODE: real settings (config.py defaults — 30 generations, CMA default popsize, 3 seeds).
#   MODE=full bash calibration/submit_matrix.sh
set -e
MODE=${MODE:-smoke}

declare -A RANGE_PRESETS=( [rangeoff]="0,0" [rangebase]="0.5,0.25" [rangeheavy]="5.0,2.5" )
# fib,myo,mono,RM,M1,M2,necrotic_healed — see docs/field_decisions.md for the early/baseline/late story
declare -A COMP_PRESETS=(
  [early]="20,5,10,10,35,20,0.05"
  [baseline]="20,15,5,5,35,20,0.15"
  [late]="35,20,2,5,15,25,0.20"
)

n=0
for range_name in "${!RANGE_PRESETS[@]}"; do
  IFS=',' read -r wmac wmyo <<< "${RANGE_PRESETS[$range_name]}"
  for scale_mode in off on; do
    include_scales=0
    [ "$scale_mode" = "on" ] && include_scales=1
    for comp_name in "${!COMP_PRESETS[@]}"; do
      IFS=',' read -r fib myo mono rm m1 m2 healed <<< "${COMP_PRESETS[$comp_name]}"
      label="${range_name}_scales${scale_mode}_${comp_name}"
      # RUN_WORKROOT/CALIB_OUT_DIR are prefixed with $MODE (2026-07-29 fix): without this, a MODE=full
      # launch while smoke jobs are still RUNNING would rmtree() a sandbox dir the smoke job's CC3D
      # process has open, crashing it — and race unpredictably on the full run's own setup too.
      export_vars="ALL,CALIB_W_RANGE_MAC=${wmac},CALIB_W_RANGE_MYO=${wmyo},CALIB_INCLUDE_SCALES=${include_scales},CALIB_PCT_FIB=${fib},CALIB_PCT_MYO=${myo},CALIB_PCT_MONO=${mono},CALIB_PCT_RM=${rm},CALIB_PCT_M1=${m1},CALIB_PCT_M2=${m2},CALIB_NECROTIC_HEALED=${healed},RUN_WORKROOT=$PWD/_runs_${MODE}_${label},CALIB_OUT_DIR=$PWD/calibration/_calib_out_${MODE}_${label}"
      if [ "$MODE" = "smoke" ]; then
        sbatch --job-name=calibsmoke_${label} --cpus-per-task=2 --time=00:45:00 \
          --export=${export_vars},CALIB_POPSIZE=2,CALIB_GENERATIONS=1,CALIB_SEEDS=1 \
          calibration/calibration_run.slurm
      else
        sbatch --job-name=calib_${label} \
          --export=${export_vars} \
          calibration/calibration_run.slurm
      fi
      n=$((n+1))
    done
  done
done
echo "submitted $n jobs (MODE=$MODE)"
