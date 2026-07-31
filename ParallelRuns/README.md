# ParallelRuns — across-run parallelism for sweeps & optimization

This runs **many independent burn-wound simulations at once**, one per core. It is a completely
different mechanism from the within-run MPI solver (`use_parallel_solver` / `pdesolvertest.py`):

| | Within-run MPI (`pdesolvertest.py`) | Across-run (this folder) |
|---|---|---|
| Parallelizes | one simulation's FiPy solve | many whole simulations |
| Mechanism | `mpirun -np N` domain decomposition | independent processes, one per core |
| Communication | ranks exchange mesh boundaries | none — embarrassingly parallel |
| Scaling | limited (small problem) | near-linear |
| Use for | a single run you must finish fast | **parameter sweeps, Morris, optimization** |

**They compete for the same cores — don't stack them.** For sweeps/optimization every run is
serial (`run_one.py` forces `use_parallel_solver = False`) and you parallelize across runs.

## How isolation works

Each `run_one()` call gets its own sandbox directory:
- The whole `Model/` dir (or a variant via the `model_dir` argument) is copied in and CC3D runs
  with `--current-dir` pointing at the copy.
- `PlotSteppable` writes `Results/` relative to its own file, which inside a copy resolves to
  `<rundir>/Results/` — so every run's CSVs are isolated even if two start in the same second.
- Parameters are injected by appending overrides to the *copied* `Parameters.py` (the real one is
  never touched); grid size, step count, processor count, and the CC3D lattice RNG seed are
  patched into the copied `burn_wound.xml` instead, since `Parameters.py` can't reach the XML.

## What's in this folder

| Path | Purpose |
|---|---|
| `run_one.py` | Run one simulation in a sandbox from an overrides dict; returns results + fitness (delegates to `calibration/objective.py`, so it works even where the `calibration` package isn't deployed). |
| `calibration/` | CMA-ES calibration: `config.py` (free/fixed parameters, search bounds), `driver.py` (the ask/evaluate/tell loop), `objective.py` (fitness function), `targets.py` (digitized calibration targets), `calibration_run.slurm` (single run), `submit_matrix.sh` (18-cell composition/range-weight matrix), `pull_best_timeseries.sh` (pulls each matrix cell's winning candidate's per-seed timeseries). |
| `morris/` | Morris sensitivity screening: `config.py`, `sampler.py`, `runner.py`, `analyze.py`, `plots.py`, `make_snapshots.py`, `morris_run.slurm`, `submit_locked_screenB.sh`. |
| `parallelization_benchmark/` | Benchmarks the within-run MPI solver against across-run parallelism at various core counts. |
| `verify_locked_runs.py` + `submit_locked_runs.sh` | Multi-seed ensemble + composition-scenario runs at a fixed ("locked") parameter set — for reporting a chosen candidate's population/field trajectories, not searching for one. |
| `verify_locked_lattice.py` + `submit_locked_lattice.sh` | Full-lattice spatial snapshots (cell positions + all fields) at the locked parameter set, for spatial figures. |

## Usage

**Smoke test** (one default run, from `ParallelRuns/`):
```bash
CC3D_PYTHON=/path/to/cc3d/python python run_one.py
```

**CMA-ES calibration** — single run or the 18-cell matrix (composition preset x range-penalty
weight x scale-inclusion), both submitted from `ParallelRuns/`:
```bash
sbatch calibration/calibration_run.slurm
bash calibration/submit_matrix.sh              # smoke mode by default; MODE=full for the real run
```
Both scripts document smoke-test-first invocations and override variables in their own header
comments — read those before committing a full run's compute budget.

**Morris sensitivity screening** (Screen A: initial conditions, Screen B: mechanistic parameters):
```bash
sbatch morris/morris_run.slurm    # refuses to run a full screen without MORRIS_CONFIRM_FULL=1
```

**Locked-parameter-set verification** (reporting a chosen candidate, not searching):
```bash
bash submit_locked_runs.sh       # 8-seed ensemble + 4 composition scenarios
bash submit_locked_lattice.sh    # full-lattice spatial snapshots, one seed
```

## The CMA-ES optimizer

`calibration/driver.py`'s `run_calibration()` is the actual ask/evaluate/tell loop: each
generation, CMA-ES proposes a population in normalized `[0,1]^d` space, every candidate is
evaluated over `config.N_SEEDS` replicate seeds (the model is stochastic) via a
`ProcessPoolExecutor`, and the mean fitness across seeds is told back to CMA-ES. Every
individual (gen, candidate, seed) evaluation is logged to `ensemble.csv`, flushed after every
row so a crash never loses completed evaluations.

CMA-ES's ask/tell cycle is sequential *across* generations, so useful concurrency is capped at
`popsize * N_SEEDS` per generation regardless of how many workers you give it.

## Gotchas (read before a big run)

- **Stochastic model → repeats.** Evaluate each parameter set with several seeds and average.
  Put an integer `"seed"` in the overrides dict: `run_one.py` seeds **both** RNGs — the Python
  `random`/`numpy.random` (via the copied `Parameters.py`) and CC3D's lattice Potts RNG (via
  `<RandomSeed>` in the copied `burn_wound.xml`). Same `(params, seed)` → identical run. None of
  your real simulation files are touched — only the per-run copies.
- **Derived parameters.** Overrides are appended after `Parameters.py` runs, so values *computed*
  from a base constant earlier (e.g. `cells_per_agent`) are not recomputed — override the derived
  value directly if you sweep it.
- **RAM, not just cores.** Cap your worker count / raise `--mem-per-cpu` so you don't exceed node
  memory.
- **Scratch, not $HOME.** Set `RUN_WORKROOT` to fast local scratch on Snellius; the sandbox copies
  are I/O-heavy.
- **`keep=False`** in `run_one()` drops the bulky `Model/` copy after a run, keeping only
  `Results/` — used throughout this folder's sweep/calibration/verification scripts to save disk.
