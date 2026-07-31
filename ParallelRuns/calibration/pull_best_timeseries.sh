#!/bin/bash
# Pulls the winning candidate's per-seed cell_counts.csv/myofib_regions.csv for each of the
# 18 calibration matrix cells (gen/cand hardcoded per cell from best_per_cell.csv) out of
# submit_matrix.sh's run sandboxes, and packages them for scp download. Feeds c4.py.
#
# Run on Snellius, in the home directory that contains burnwound_run/:
#   bash pull_best_timeseries.sh
set -e
mkdir -p ~/calib_matrix_timeseries

mkdir -p ~/calib_matrix_timeseries/rangeheavy_scalesoff_baseline
find ~/burnwound_run/ParallelRuns/_runs_full_rangeheavy_scalesoff_baseline/cma_g7_c1_s1/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangeheavy_scalesoff_baseline cma_g7_c1_s1 \; 2>/dev/null || true
find ~/burnwound_run/ParallelRuns/_runs_full_rangeheavy_scalesoff_baseline/cma_g7_c1_s2/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangeheavy_scalesoff_baseline cma_g7_c1_s2 \; 2>/dev/null || true
find ~/burnwound_run/ParallelRuns/_runs_full_rangeheavy_scalesoff_baseline/cma_g7_c1_s3/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangeheavy_scalesoff_baseline cma_g7_c1_s3 \; 2>/dev/null || true

mkdir -p ~/calib_matrix_timeseries/rangeheavy_scalesoff_early
find ~/burnwound_run/ParallelRuns/_runs_full_rangeheavy_scalesoff_early/cma_g6_c8_s1/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangeheavy_scalesoff_early cma_g6_c8_s1 \; 2>/dev/null || true
find ~/burnwound_run/ParallelRuns/_runs_full_rangeheavy_scalesoff_early/cma_g6_c8_s2/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangeheavy_scalesoff_early cma_g6_c8_s2 \; 2>/dev/null || true
find ~/burnwound_run/ParallelRuns/_runs_full_rangeheavy_scalesoff_early/cma_g6_c8_s3/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangeheavy_scalesoff_early cma_g6_c8_s3 \; 2>/dev/null || true

mkdir -p ~/calib_matrix_timeseries/rangeheavy_scalesoff_late
find ~/burnwound_run/ParallelRuns/_runs_full_rangeheavy_scalesoff_late/cma_g3_c1_s1/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangeheavy_scalesoff_late cma_g3_c1_s1 \; 2>/dev/null || true
find ~/burnwound_run/ParallelRuns/_runs_full_rangeheavy_scalesoff_late/cma_g3_c1_s2/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangeheavy_scalesoff_late cma_g3_c1_s2 \; 2>/dev/null || true
find ~/burnwound_run/ParallelRuns/_runs_full_rangeheavy_scalesoff_late/cma_g3_c1_s3/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangeheavy_scalesoff_late cma_g3_c1_s3 \; 2>/dev/null || true

mkdir -p ~/calib_matrix_timeseries/rangeheavy_scaleson_baseline
find ~/burnwound_run/ParallelRuns/_runs_full_rangeheavy_scaleson_baseline/cma_g6_c2_s1/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangeheavy_scaleson_baseline cma_g6_c2_s1 \; 2>/dev/null || true
find ~/burnwound_run/ParallelRuns/_runs_full_rangeheavy_scaleson_baseline/cma_g6_c2_s2/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangeheavy_scaleson_baseline cma_g6_c2_s2 \; 2>/dev/null || true
find ~/burnwound_run/ParallelRuns/_runs_full_rangeheavy_scaleson_baseline/cma_g6_c2_s3/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangeheavy_scaleson_baseline cma_g6_c2_s3 \; 2>/dev/null || true

mkdir -p ~/calib_matrix_timeseries/rangeheavy_scaleson_early
find ~/burnwound_run/ParallelRuns/_runs_full_rangeheavy_scaleson_early/cma_g7_c2_s1/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangeheavy_scaleson_early cma_g7_c2_s1 \; 2>/dev/null || true
find ~/burnwound_run/ParallelRuns/_runs_full_rangeheavy_scaleson_early/cma_g7_c2_s2/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangeheavy_scaleson_early cma_g7_c2_s2 \; 2>/dev/null || true
find ~/burnwound_run/ParallelRuns/_runs_full_rangeheavy_scaleson_early/cma_g7_c2_s3/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangeheavy_scaleson_early cma_g7_c2_s3 \; 2>/dev/null || true

mkdir -p ~/calib_matrix_timeseries/rangeheavy_scaleson_late
find ~/burnwound_run/ParallelRuns/_runs_full_rangeheavy_scaleson_late/cma_g2_c8_s1/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangeheavy_scaleson_late cma_g2_c8_s1 \; 2>/dev/null || true
find ~/burnwound_run/ParallelRuns/_runs_full_rangeheavy_scaleson_late/cma_g2_c8_s2/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangeheavy_scaleson_late cma_g2_c8_s2 \; 2>/dev/null || true
find ~/burnwound_run/ParallelRuns/_runs_full_rangeheavy_scaleson_late/cma_g2_c8_s3/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangeheavy_scaleson_late cma_g2_c8_s3 \; 2>/dev/null || true

mkdir -p ~/calib_matrix_timeseries/rangeoff_scalesoff_baseline
find ~/burnwound_run/ParallelRuns/_runs_full_rangeoff_scalesoff_baseline/cma_g5_c4_s1/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangeoff_scalesoff_baseline cma_g5_c4_s1 \; 2>/dev/null || true
find ~/burnwound_run/ParallelRuns/_runs_full_rangeoff_scalesoff_baseline/cma_g5_c4_s2/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangeoff_scalesoff_baseline cma_g5_c4_s2 \; 2>/dev/null || true
find ~/burnwound_run/ParallelRuns/_runs_full_rangeoff_scalesoff_baseline/cma_g5_c4_s3/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangeoff_scalesoff_baseline cma_g5_c4_s3 \; 2>/dev/null || true

mkdir -p ~/calib_matrix_timeseries/rangeoff_scalesoff_early
find ~/burnwound_run/ParallelRuns/_runs_full_rangeoff_scalesoff_early/cma_g5_c4_s1/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangeoff_scalesoff_early cma_g5_c4_s1 \; 2>/dev/null || true
find ~/burnwound_run/ParallelRuns/_runs_full_rangeoff_scalesoff_early/cma_g5_c4_s2/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangeoff_scalesoff_early cma_g5_c4_s2 \; 2>/dev/null || true
find ~/burnwound_run/ParallelRuns/_runs_full_rangeoff_scalesoff_early/cma_g5_c4_s3/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangeoff_scalesoff_early cma_g5_c4_s3 \; 2>/dev/null || true

mkdir -p ~/calib_matrix_timeseries/rangeoff_scalesoff_late
find ~/burnwound_run/ParallelRuns/_runs_full_rangeoff_scalesoff_late/cma_g3_c8_s1/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangeoff_scalesoff_late cma_g3_c8_s1 \; 2>/dev/null || true
find ~/burnwound_run/ParallelRuns/_runs_full_rangeoff_scalesoff_late/cma_g3_c8_s2/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangeoff_scalesoff_late cma_g3_c8_s2 \; 2>/dev/null || true
find ~/burnwound_run/ParallelRuns/_runs_full_rangeoff_scalesoff_late/cma_g3_c8_s3/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangeoff_scalesoff_late cma_g3_c8_s3 \; 2>/dev/null || true

mkdir -p ~/calib_matrix_timeseries/rangeoff_scaleson_baseline
find ~/burnwound_run/ParallelRuns/_runs_full_rangeoff_scaleson_baseline/cma_g3_c6_s1/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangeoff_scaleson_baseline cma_g3_c6_s1 \; 2>/dev/null || true
find ~/burnwound_run/ParallelRuns/_runs_full_rangeoff_scaleson_baseline/cma_g3_c6_s2/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangeoff_scaleson_baseline cma_g3_c6_s2 \; 2>/dev/null || true
find ~/burnwound_run/ParallelRuns/_runs_full_rangeoff_scaleson_baseline/cma_g3_c6_s3/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangeoff_scaleson_baseline cma_g3_c6_s3 \; 2>/dev/null || true

mkdir -p ~/calib_matrix_timeseries/rangeoff_scaleson_early
find ~/burnwound_run/ParallelRuns/_runs_full_rangeoff_scaleson_early/cma_g7_c2_s1/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangeoff_scaleson_early cma_g7_c2_s1 \; 2>/dev/null || true
find ~/burnwound_run/ParallelRuns/_runs_full_rangeoff_scaleson_early/cma_g7_c2_s2/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangeoff_scaleson_early cma_g7_c2_s2 \; 2>/dev/null || true
find ~/burnwound_run/ParallelRuns/_runs_full_rangeoff_scaleson_early/cma_g7_c2_s3/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangeoff_scaleson_early cma_g7_c2_s3 \; 2>/dev/null || true

mkdir -p ~/calib_matrix_timeseries/rangeoff_scaleson_late
find ~/burnwound_run/ParallelRuns/_runs_full_rangeoff_scaleson_late/cma_g4_c5_s1/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangeoff_scaleson_late cma_g4_c5_s1 \; 2>/dev/null || true
find ~/burnwound_run/ParallelRuns/_runs_full_rangeoff_scaleson_late/cma_g4_c5_s2/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangeoff_scaleson_late cma_g4_c5_s2 \; 2>/dev/null || true
find ~/burnwound_run/ParallelRuns/_runs_full_rangeoff_scaleson_late/cma_g4_c5_s3/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangeoff_scaleson_late cma_g4_c5_s3 \; 2>/dev/null || true

mkdir -p ~/calib_matrix_timeseries/rangebase_scalesoff_baseline
find ~/burnwound_run/ParallelRuns/_runs_full_rangebase_scalesoff_baseline/cma_g3_c3_s1/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangebase_scalesoff_baseline cma_g3_c3_s1 \; 2>/dev/null || true
find ~/burnwound_run/ParallelRuns/_runs_full_rangebase_scalesoff_baseline/cma_g3_c3_s2/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangebase_scalesoff_baseline cma_g3_c3_s2 \; 2>/dev/null || true
find ~/burnwound_run/ParallelRuns/_runs_full_rangebase_scalesoff_baseline/cma_g3_c3_s3/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangebase_scalesoff_baseline cma_g3_c3_s3 \; 2>/dev/null || true

mkdir -p ~/calib_matrix_timeseries/rangebase_scalesoff_early
find ~/burnwound_run/ParallelRuns/_runs_full_rangebase_scalesoff_early/cma_g2_c6_s1/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangebase_scalesoff_early cma_g2_c6_s1 \; 2>/dev/null || true
find ~/burnwound_run/ParallelRuns/_runs_full_rangebase_scalesoff_early/cma_g2_c6_s2/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangebase_scalesoff_early cma_g2_c6_s2 \; 2>/dev/null || true
find ~/burnwound_run/ParallelRuns/_runs_full_rangebase_scalesoff_early/cma_g2_c6_s3/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangebase_scalesoff_early cma_g2_c6_s3 \; 2>/dev/null || true

mkdir -p ~/calib_matrix_timeseries/rangebase_scalesoff_late
find ~/burnwound_run/ParallelRuns/_runs_full_rangebase_scalesoff_late/cma_g7_c4_s1/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangebase_scalesoff_late cma_g7_c4_s1 \; 2>/dev/null || true
find ~/burnwound_run/ParallelRuns/_runs_full_rangebase_scalesoff_late/cma_g7_c4_s2/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangebase_scalesoff_late cma_g7_c4_s2 \; 2>/dev/null || true
find ~/burnwound_run/ParallelRuns/_runs_full_rangebase_scalesoff_late/cma_g7_c4_s3/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangebase_scalesoff_late cma_g7_c4_s3 \; 2>/dev/null || true

mkdir -p ~/calib_matrix_timeseries/rangebase_scaleson_baseline
find ~/burnwound_run/ParallelRuns/_runs_full_rangebase_scaleson_baseline/cma_g4_c2_s1/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangebase_scaleson_baseline cma_g4_c2_s1 \; 2>/dev/null || true
find ~/burnwound_run/ParallelRuns/_runs_full_rangebase_scaleson_baseline/cma_g4_c2_s2/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangebase_scaleson_baseline cma_g4_c2_s2 \; 2>/dev/null || true
find ~/burnwound_run/ParallelRuns/_runs_full_rangebase_scaleson_baseline/cma_g4_c2_s3/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangebase_scaleson_baseline cma_g4_c2_s3 \; 2>/dev/null || true

mkdir -p ~/calib_matrix_timeseries/rangebase_scaleson_early
find ~/burnwound_run/ParallelRuns/_runs_full_rangebase_scaleson_early/cma_g6_c0_s1/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangebase_scaleson_early cma_g6_c0_s1 \; 2>/dev/null || true
find ~/burnwound_run/ParallelRuns/_runs_full_rangebase_scaleson_early/cma_g6_c0_s2/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangebase_scaleson_early cma_g6_c0_s2 \; 2>/dev/null || true
find ~/burnwound_run/ParallelRuns/_runs_full_rangebase_scaleson_early/cma_g6_c0_s3/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangebase_scaleson_early cma_g6_c0_s3 \; 2>/dev/null || true

mkdir -p ~/calib_matrix_timeseries/rangebase_scaleson_late
find ~/burnwound_run/ParallelRuns/_runs_full_rangebase_scaleson_late/cma_g4_c2_s1/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangebase_scaleson_late cma_g4_c2_s1 \; 2>/dev/null || true
find ~/burnwound_run/ParallelRuns/_runs_full_rangebase_scaleson_late/cma_g4_c2_s2/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangebase_scaleson_late cma_g4_c2_s2 \; 2>/dev/null || true
find ~/burnwound_run/ParallelRuns/_runs_full_rangebase_scaleson_late/cma_g4_c2_s3/Results/runs \( -name cell_counts.csv -o -name myofib_regions.csv \) -exec bash -c 'cp "$1" "$2/${3}_$(basename "$1")"' _ {} ~/calib_matrix_timeseries/rangebase_scaleson_late cma_g4_c2_s3 \; 2>/dev/null || true

tar czf ~/calib_matrix_timeseries.tar.gz -C ~ calib_matrix_timeseries
ls -lh ~/calib_matrix_timeseries.tar.gz
find ~/calib_matrix_timeseries -type f | wc -l
