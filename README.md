# Burn Wound Healing — Agent-Based Model

A CompuCell3D (CC3D) agent-based model of burn wound healing, coupled to a FiPy-solved
reaction-diffusion system for the signaling fields that drive cell recruitment, differentiation,
and chemotaxis. Cells (fibroblasts, myofibroblasts, monocytes/macrophage subtypes, dead cells)
live on a Cellular Potts lattice; five diffusing signals (MMP, PDGF, AI, PI, DAMPS) and two
collagen fields (type I/III) couple the cell population to tissue-level wound closure.

The repository also contains the calibration (CMA-ES), sensitivity analysis (Morris screening),
and parallelization tooling used to run and analyze large batches of simulations on a cluster
(Snellius).

## Attribution

This code was written for the Master's thesis:

**Frederieke Loth** — Computational Science Master Thesis, Universiteit van Amsterdam
Research group: SEEDBiomed
Supervision: Roland Bumbuc, MSc
Examiner: dr. Vivek Sheraton Muniraj

## License

MIT License — see [LICENSE](LICENSE).

## Repository structure

```
Model/
  burn_wound.cc3d              CC3D project file (entry point — open this in the CC3D Player)
  Simulation/
    burn_wound.xml              CC3D XML: lattice, plugins, fields, boundary conditions
    burn_wound.py                CC3D entry script: registers steppables in run order
    burn_woundSteppables.py      All steppables: annealing, cell mechanics/differentiation,
                                  wound geometry, recruitment, mitosis, ECM/collagen, death/
                                  clearance, diagnostic CSV output
    Parameters.py                All model parameters (grid, CPM mechanics, field diffusion/
                                  secretion/decay, differentiation, annealing schedule)
    pdetest.py                   In-process FiPy reaction-diffusion solver (laptop / serial)
    pdesolvertest.py             Standalone MPI/PETSc FiPy solver (spawned for the parallel path)
    make_fixture.py               Generates a standalone TMP/ fixture to test pdesolvertest.py
                                  without CC3D
    decay_check.py                Decay-constant calibration helper (steady-state protocol)
    plot_results.py                Per-run diagnostic plots from Results/runs/<timestamp>/
    plot_findings.py               Cross-run / investigation-level plots (e.g. performance sweeps)
    tests/                        Unit tests for Parameters.py / plot_results.py

ParallelRuns/
  run_one.py                     Run one simulation in an isolated sandbox with a given parameter
                                  overrides dict — the unit every sweep/calibration/Morris run
                                  builds on
  verify_locked_runs.py            Multi-seed ensemble + composition-scenario runs at the locked
                                  parameter set (feeds thesis_figures E1/E2/E3/F)
  verify_locked_lattice.py         Full-lattice spatial snapshots at the locked parameter set
                                  (feeds thesis_figures E4)
  submit_locked_runs.sh            SLURM wrapper for verify_locked_runs.py
  submit_locked_lattice.sh         SLURM wrapper for verify_locked_lattice.py
  calibration/                    CMA-ES calibration: config.py (free/fixed parameters, search
                                  bounds), driver.py (CMA-ES loop), objective.py (fitness function),
                                  targets.py (digitized calibration targets), calibration_run.slurm
                                  (single run), submit_matrix.sh (18-cell matrix),
                                  pull_best_timeseries.sh (pulls each matrix cell's winning
                                  candidate's per-seed timeseries; feeds thesis_figures C4)
  morris/                        Morris sensitivity screening: config.py, sampler.py, runner.py,
                                  analyze.py, plots.py, morris_run.slurm
  parallelization_benchmark/       Benchmarks for the within-run MPI solver vs. across-run
                                  parallelism
  README.md                      Details on the across-run parallelism / sandboxing mechanism

thesis_figures/                  Thesis figure scripts, one folder per section, sharing one style.py
  style.py                        Shared matplotlib style (thesis-matched sizing/font/palette)
  C/                             Calibration figures (C2, C3, C4, C5)
  D/                              Morris sensitivity figures (D1)
  E/                              Locked-run population/field/spatial figures (E1-E4)
  F/                              Combined figures (F_E5_combined, plus its e5.py/f1.py deps)

Data/                            Optional external data + generated init_params.json (see below)
Results/                         Simulation output (created at runtime; empty in this repo)
Figures/                         Figures from the thesis
```

## Requirements

- [CompuCell3D](https://compucell3d.org/) (developed against 4.2.3/4.9.0; the CC3D Python
  environment provides its own Python interpreter)
- FiPy, mpi4py, petsc4py (for the reaction-diffusion solver)
- numpy, pandas, matplotlib
- For calibration: `cma`
- For Morris sensitivity analysis: `SALib`, `scipy`
- For tests: `pytest`

There is no `requirements.txt` — install these into the CC3D-provided Python environment (CC3D
ships its own conda/miniconda environment; do not use a separate system Python for anything that
imports `cc3d`).

## Running a single simulation

**CC3D Player (GUI):** open `Model/burn_wound.cc3d`.

**Headless / command line**, using the CC3D-provided Python interpreter:

```bash
python -m cc3d.run_script -i Model/burn_wound.cc3d --current-dir Model -o <output_dir>
```

**Scripted single run with parameter overrides**, from `ParallelRuns/`:

```bash
cd ParallelRuns
CC3D_PYTHON=/path/to/cc3d/python python run_one.py   # smoke test: one run, default params
```

`run_one.py` is what every sweep/calibration/Morris run below calls under the hood — it copies
`Model/` into an isolated sandbox, patches the copied `Parameters.py` with an overrides dict,
runs CC3D headless, and returns where the results (and, for calibration, the fitness) landed.

Simulation output (cell counts, field means, ECM coverage, events, myofib regions) is written as
CSVs to `Results/runs/<timestamp>/`. Plot it with:

```bash
python Model/Simulation/plot_results.py Results/runs/<timestamp>/
```

## Calibration, sensitivity analysis, and parallelization

See [`ParallelRuns/README.md`](ParallelRuns/README.md) for the across-run parallelism /
sandboxing mechanism, and the `.slurm` scripts in `ParallelRuns/calibration/` and
`ParallelRuns/morris/` for cluster (Snellius) usage examples, including smoke tests before
committing a full run's compute budget.

## Reproducing the thesis figures

The real Snellius output behind almost every figure ships with this repo under `Data/` (see
`Data/PROVENANCE.md` for exactly what's in there and which script produced it) — most figures
render directly, no Snellius round-trip needed:

```bash
python thesis_figures/C/c2_single.py
python thesis_figures/D/d1.py
python thesis_figures/E/e1.py
python thesis_figures/F/f_e5_combined.py
```
Each writes a `.pdf`/`.png` pair to `Results/thesis_figures/`. Copy whichever ones you want to
keep into `Figures/`.

**Exception: E4_fields_grid and E4_lattice_ratio_grid.** Their input is full-lattice spatial
snapshots (~25MB of `.npz` files) — excluded from `Data/` to keep the repo light. Regenerate them
first (from `ParallelRuns/`, with `CC3D_PYTHON` pointing at your CC3D Python environment):
```bash
bash submit_locked_lattice.sh
python ../thesis_figures/E/e4_fields_grid.py
python ../thesis_figures/E/e4_lattice_ratio_grid.py
```

### Regenerating Data/ itself from scratch

If you want to rerun the underlying calibration/verification pipeline rather than trust what's
checked in, from `ParallelRuns/` (`CC3D_PYTHON` set):

```bash
bash calibration/submit_matrix.sh  # 18-cell matrix; smoke mode by default, MODE=full for real
bash calibration/pull_best_timeseries.sh # on Snellius, after the matrix finishes
sbatch calibration/calibration_run.slurm # single calibration run
bash submit_locked_runs.sh # locked-parameter-set ensemble + composition scenarios
python morris/make_snapshots.py # one-time: generates the 3 Screen-B seed snapshots
bash morris/submit_locked_screenB.sh # Morris Screen B, anchored on the locked parameter set
```
Each writes to its own `Results/...`/`ParallelRuns/..._results/` location (gitignored) — copy the
relevant CSVs into the matching `Data/` subfolder to replace what's checked in.

## Data/

Ships the real calibration/verification results behind the thesis figures — see
`Data/PROVENANCE.md` for what's in each subfolder, how it was generated, and which figures it
feeds. Separately, `Parameters.py` ships literature-based default values for initial cell-type
proportions and can optionally instead read them from a `Data/init_params.json` file with the
same schema, if one is provided (controlled by `Parameters.use_init_params_json`, `False` by
default) — this is unrelated to the figure-provenance data above.

## Tests

```bash
# Model-level tests (standalone):
pytest Model/Simulation/tests/

# ParallelRuns tests (must run from ParallelRuns/, so calibration/morris import as packages):
cd ParallelRuns
pytest
```
