"""Parallelization speedup benchmark: sweeps CC3D's own NumberOfProcessors (Potts kernel) x the
FiPy MPI solver's n_solver_procs on the current production 200x200 snapshot, to find real
wall-clock speedup and the optimal setting. Combos run STRICTLY SEQUENTIALLY (never concurrently)
— concurrent combos on the same node would contend for cores and corrupt the timing measurements
this benchmark exists to produce. See
docs/superpowers/specs/2026-07-31-parallelization-benchmark-design.md.

Run standalone (real CC3D, Snellius-only for use_parallel_solver=True combos):
    BENCH_SNAPSHOT=/abs/path/to/annealing_snapshot.npz python benchmark_run.py
"""
import csv
import os
import time
from pathlib import Path


def _int_list_env(name, default):
    v = os.environ.get(name)
    return [int(x) for x in v.split(",")] if v else default


SNAPSHOT = os.environ.get("BENCH_SNAPSHOT", "SET_BENCH_SNAPSHOT")
STEPS = int(os.environ.get("BENCH_STEPS", "1000"))
REPEATS = int(os.environ.get("BENCH_REPEATS", "2"))
PROC_VALUES = _int_list_env("BENCH_PROC_VALUES", [1, 2, 4, 8, 16])
SOLVER_PROC_VALUES = _int_list_env("BENCH_SOLVER_PROC_VALUES", [1, 2, 4, 8, 16])
TIMEOUT = int(os.environ.get("BENCH_TIMEOUT", "1800"))   # seconds; caps one combo so a hang doesn't burn the whole sweep

FIELDNAMES = ["number_of_processors", "use_parallel_solver", "n_solver_procs",
              "repeat", "wall_seconds", "s_per_mcs", "returncode", "stderr_tail"]


def build_combos(proc_values, solver_proc_values, repeats):
    """One dict per (config, repeat): for each NumberOfProcessors value, `repeats` solver-off
    baseline combos, then `repeats` combos for every n_solver_procs value."""
    combos = []
    for n in proc_values:
        for rep in range(repeats):
            combos.append({"number_of_processors": n, "use_parallel_solver": False,
                            "n_solver_procs": None, "repeat": rep})
        for sp in solver_proc_values:
            for rep in range(repeats):
                combos.append({"number_of_processors": n, "use_parallel_solver": True,
                                "n_solver_procs": sp, "repeat": rep})
    return combos


def _overrides_for(combo, snapshot, steps):
    ov = {"annealing_snapshot_path": snapshot, "nx": 200, "ny": 200, "steps": steps, "seed": 1,
          "number_of_processors": combo["number_of_processors"],
          "use_parallel_solver": combo["use_parallel_solver"]}
    if combo["use_parallel_solver"]:
        ov["n_solver_procs"] = combo["n_solver_procs"]
    return ov


def _run_id_for(combo, index):
    solver_tag = f"solver{combo['n_solver_procs']}" if combo["use_parallel_solver"] else "nosolver"
    return f"bench_np{combo['number_of_processors']}_{solver_tag}_rep{combo['repeat']}_{index:03d}"


def run_benchmark(run_one_fn, out_csv, snapshot=None, steps=None, proc_values=None,
                   solver_proc_values=None, repeats=None):
    """Run every combo sequentially, writing one CSV row immediately after each run so a
    crash/timeout mid-sweep loses nothing already measured. A run_one_fn that raises (e.g. a
    subprocess timeout) is caught, not propagated — one bad combo must not abort the rest of a
    multi-hour sweep."""
    snapshot = snapshot if snapshot is not None else SNAPSHOT
    steps = steps if steps is not None else STEPS
    proc_values = proc_values if proc_values is not None else PROC_VALUES
    solver_proc_values = solver_proc_values if solver_proc_values is not None else SOLVER_PROC_VALUES
    repeats = repeats if repeats is not None else REPEATS
    combos = build_combos(proc_values, solver_proc_values, repeats)
    out_csv = Path(out_csv)
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    n_ok = 0
    with open(out_csv, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=FIELDNAMES)
        writer.writeheader()
        for i, combo in enumerate(combos):
            run_id = _run_id_for(combo, i)
            overrides = _overrides_for(combo, snapshot, steps)
            t0 = time.perf_counter()
            try:
                r = run_one_fn(overrides, run_id, keep=False, timeout=TIMEOUT)
            except Exception as exc:
                r = {"returncode": -1, "stderr_tail": repr(exc)}
            wall = time.perf_counter() - t0
            row = {"number_of_processors": combo["number_of_processors"],
                   "use_parallel_solver": combo["use_parallel_solver"],
                   "n_solver_procs": combo["n_solver_procs"], "repeat": combo["repeat"],
                   "wall_seconds": wall, "s_per_mcs": wall / steps,
                   "returncode": r.get("returncode", 1), "stderr_tail": r.get("stderr_tail", "")}
            writer.writerow(row)
            fh.flush()
            n_ok += int(row["returncode"] == 0)
            print(f"[{i + 1}/{len(combos)}] {run_id}: rc={row['returncode']} wall={wall:.1f}s")
    return {"csv": str(out_csv), "n_ok": n_ok, "n_total": len(combos)}


if __name__ == "__main__":
    from run_one import run_one
    out = os.environ.get("BENCH_OUT", "parallelization_benchmark.csv")
    result = run_benchmark(run_one, out)
    print(f"done: {result['n_ok']}/{result['n_total']} succeeded -> {result['csv']}")
