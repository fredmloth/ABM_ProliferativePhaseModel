# Data provenance

Every dataset here is real Snellius output, checked in so the thesis figures (`thesis_figures/`)
can be regenerated without a cluster round-trip. Lattice spatial snapshots (E4's `.npz` data,
~25MB) are the one exception — not included; regenerate via `ParallelRuns/verify_locked_lattice.py`
if needed (see `ParallelRuns/README.md`).

## calibration_single/

One CMA-ES calibration run (22 generations, 9 candidates/gen x 3 seeds), 2026-07-25.
Produced by `ParallelRuns/calibration/calibration_run.slurm` (default single-run mode).
Feeds: `thesis_figures/C/c2_single.py` → `C2_single_convergence`.

- `ensemble.csv` — every (gen, cand, seed) evaluation: parameters, fitness, observables.

## calibration_matrix/

The 18-cell calibration matrix — 3 range-penalty-weight presets (`rangeoff`/`rangebase`/
`rangeheavy`) x 2 scale-inclusion modes (`scaleson`/`scalesoff`) x 3 composition-timing presets
(`baseline`/`early`/`late`) — 2026-07-29. Produced by `ParallelRuns/calibration/submit_matrix.sh`
(`MODE=full`). `rangebase` = the range-penalty weights already at `config.py`'s original
untuned default (0.5/0.25), tested as one arm of the comparison (see `_calib_out_full_<label>/`
for each cell's full CMA-ES run).

- `_calib_out_full_<label>/ensemble.csv` — one per cell, same schema as calibration_single.
- `best_per_cell.csv` / `.json` — each cell's best candidate (mean fitness over ≥2/3 seeds).
- `calib_matrix_timeseries/<label>/*_cell_counts.csv`, `*_myofib_regions.csv` — per-seed
  timeseries for each cell's winning candidate, pulled via
  `ParallelRuns/calibration/pull_best_timeseries.sh`.

**The locked parameter set** — `rangebase_scalesoff_late`, gen7/cand4, mean fitness 2.707 — was
chosen as the model's final configuration over the matrix's best-by-fitness cell
(`rangeoff_scalesoff_late`, fitness 1.708): that cell's fibroblast count grows unbounded through
day 15 with no plateau, while `rangebase_scalesoff_late` plateaus and declines — judged the more
biologically plausible trajectory despite the worse fit (population-only comparison; no signal
field data existed for either candidate at decision time). This is the parameter set hardcoded
into `Model/Simulation/Parameters.py` and reused by every "locked" dataset below.

Feeds: `thesis_figures/C/{c2,c3,c4,c5}.py` → `C2_panels`, `C2_overlay`, `C3_matrix`,
`C4_macrophage`, `C4_myofibroblast`, `C5_objective_terms`.

## locked_runs/

Verification runs at the locked parameter set, 2026-07-31. Produced by
`ParallelRuns/verify_locked_runs.py` (via `submit_locked_runs.sh`): fresh annealing, shortened
pre-biology timing (`_biology_start_mcs=3000`), LATE composition preset
(`pct_fib=35,myo=20,mono=2,RM=5,M1=15,M2=25`, `start_necrotic_healed=0.20`).

- `ensemble_s1..8/` — 8-seed ensemble, same composition, full CSVs (cell_counts, field_means,
  myofib_regions, ecm_coverage, events_cumulative, field_max).
- `scenario_{fib,myo,m1,m2}_high_s1..3/` — 4 composition-redistribution scenarios (3 seeds each),
  holding the fib+myo pool and M1+M2 pool fixed at LATE's totals and redistributing within each
  pair, to test sensitivity to which cell type dominates.

Feeds: `thesis_figures/E/{e1,e2,e3}.py`, `thesis_figures/F/{e5,f1,f_e5_combined}.py` →
`E1_combined`, `E2_combined`, `E3_collagen_levels`, `E3_collagen_ratio`, `F_E5_combined`
(and `E5_combined`/`F1_panels`/`F1_overlay`, not separately requested but produced as a
side effect of the same scripts).

## morris_screenB_locked/

Morris sensitivity screen, Screen B (14 mechanistic parameters), r=15 trajectories, anchored on
the locked parameter set, 2026-07-31. Produced by `ParallelRuns/morris/submit_locked_screenB.sh`
(reuses the existing baseline-composition Screen B snapshot set;
`p_phago=0.062669` is the locked candidate's own value, not the earlier background run's).

- `problem_B.json` / `design_B.csv` — the sampled parameter design (SALib Morris).
- `morris_runs_B.csv` — raw per-run output metrics.
- `morris_indices_B.csv` — computed mu*/sigma sensitivity indices.
- `noise_floor_B.csv` — replicate-seed spread, to distinguish real sensitivity from simulation
  noise.

Feeds: `thesis_figures/D/d1.py` → `D1_morris_heatmap`.
