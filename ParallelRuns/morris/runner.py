"""Execute a Morris design: every (design row x replicate seed) through run_one, reduced to Y values.

The design and its problem dict are PERSISTED rather than regenerated at analysis time — a changed
bound in config.py would otherwise silently yield a different design that SALib still accepts.
"""
import csv
import json
import math
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from . import config as C, metrics, sampler


def _task_rows(screen, problem, X, n_seeds, window):
    """One task per (design row x replicate seed). Screen B pins seed -> snapshot so that two runs
    being differenced by Morris share an annealed starting state (common random numbers)."""
    use_snapshot = C.USES_SNAPSHOT[screen]
    for row_idx, row in enumerate(X):
        overrides = sampler.x_row_to_overrides(screen, problem, row)
        for seed in C.SEEDS[:n_seeds]:
            ov = {**overrides, "seed": seed, "steps": window["run_steps"]}
            if use_snapshot:
                snap = C.snapshot_path(seed)
                if not Path(snap).exists():
                    raise FileNotFoundError(
                        f"screen {screen} needs a per-seed annealing snapshot that is missing: "
                        f"{snap} — generate it first (see the snapshot-generation task)")
                ov["annealing_snapshot_path"] = snap
            yield {"screen": screen, "row": row_idx, "seed": seed,
                   "run_id": f"morris{screen}_r{row_idx:04d}_s{seed}",
                   "overrides": ov, "window": window}


def _execute(task, run_one_fn):
    """Run one simulation and reduce it to Y values; a failure yields NaNs, never an exception.

    run_one_fn is caught, not just a nonzero returncode: a raised TimeoutExpired/OSError/etc from
    one bad run must not abort the rest of a ~660-run sweep (pool.map would otherwise propagate it
    at the `for res in results:` iteration and kill every row after it)."""
    try:
        r = run_one_fn(task["overrides"], task["run_id"], keep=False, model_dir=C.MODEL_DIR)
    except Exception as exc:
        print(f"[{task['run_id']}] run_one_fn raised: {exc!r}")
        r = {"returncode": -1, "results_dir": None}
    w = task["window"]
    y = (metrics.metrics_from(Path(r["results_dir"]), w["mcs_early"], w["mcs_end"], w["span_days"])
         if r.get("returncode", 1) == 0 else None)
    out = {"screen": task["screen"], "row": task["row"], "seed": task["seed"],
           "run_id": task["run_id"], "returncode": r.get("returncode", 1)}
    out.update({k: (y[k] if y else math.nan) for k in metrics.Y_COLUMNS})
    return out


def _execute_star(args):
    """Top-level picklable wrapper so ProcessPoolExecutor can ship _execute to a subprocess."""
    return _execute(*args)


def run_design(screen, run_one_fn, out_dir, r=None, n_seeds=None, max_workers=None):
    """Generate a screen's design, run every (row x seed) task through run_one_fn, and write
    design/problem/runs CSVs to out_dir. Returns their paths plus a success count."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    n_seeds = int(n_seeds or C.N_SEEDS)
    window = C.window_for(screen)   # resolved ONCE in the parent, then shipped with each task
    problem, X = sampler.generate_design(screen, r=r)

    (out_dir / f"problem_{screen}.json").write_text(json.dumps(problem, indent=2))
    with open(out_dir / f"design_{screen}.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["row"] + problem["names"])
        for i, row in enumerate(X):
            w.writerow([i] + [float(v) for v in row])

    tasks = list(_task_rows(screen, problem, X, n_seeds, window))
    # Per-screen filename (matches design_<screen>.csv/problem_<screen>.json): opened "w", so an
    # unsuffixed shared name would let running the second screen into the same out_dir truncate
    # the first screen's results.
    runs_path = out_dir / f"morris_runs_{screen}.csv"
    fieldnames = ["screen", "row", "seed", "run_id", "returncode"] + metrics.Y_COLUMNS
    n_ok = 0
    with open(runs_path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        if max_workers:
            with ProcessPoolExecutor(max_workers=int(max_workers)) as pool:
                results = pool.map(_execute_star, [(t, run_one_fn) for t in tasks])
                for res in results:
                    writer.writerow(res)
                    fh.flush()   # each run costs minutes; a crash must not lose completed rows
                    n_ok += int(res["returncode"] == 0)
        else:
            for t in tasks:
                res = _execute(t, run_one_fn)
                writer.writerow(res)
                fh.flush()
                n_ok += int(res["returncode"] == 0)

    return {"design_csv": str(out_dir / f"design_{screen}.csv"),
            "problem_json": str(out_dir / f"problem_{screen}.json"),
            "runs_csv": str(runs_path), "n_ok": n_ok, "n_total": len(tasks)}
