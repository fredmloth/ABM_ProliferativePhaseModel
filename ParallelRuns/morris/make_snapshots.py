"""Generate the per-seed annealing snapshots Screen B reuses.

AnnealingSteppable.step() saves Model/Simulation/annealing_snapshot.npz inside run_one's sandbox
when mcs reaches _biology_true_start_mcs, so a snapshot is just a short run kept on disk. One per
replicate seed, pinned seed->snapshot in runner.py, so Morris differences two runs that share an
annealed state instead of two independent anneals.
"""
import os
import shutil
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from . import config as C


def snapshot_overrides(seed):
    """Exactly the conditions Screen B holds fixed. No mechanistic parameter matters here: none of
    them act before _biology_true_start_mcs (secretion suppressed, biology gated off)."""
    return {**C.FIXED_OVERRIDES, "seed": int(seed), "steps": C.SNAPSHOT_GEN_STEPS}


def _one(args):
    seed, run_one_fn = args
    run_id = f"morris_snapgen_s{int(seed)}"
    r = run_one_fn(snapshot_overrides(seed), run_id, keep=True, model_dir=C.MODEL_DIR)
    if r.get("returncode", 1) != 0:
        raise RuntimeError(f"snapshot generation failed for seed {seed}: {r.get('stderr_tail','')}")
    rundir = Path(r.get("rundir") or Path(r["results_dir"]).parent)
    produced = rundir / "Model" / "Simulation" / "annealing_snapshot.npz"
    if not produced.exists():
        raise RuntimeError(
            f"seed {seed}: run finished but {produced} was never written — the run probably did "
            f"not reach _biology_true_start_mcs ({C.BIOLOGY_START_FRESH_MCS})")
    dest = Path(C.snapshot_path(seed))
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(produced, dest)
    shutil.rmtree(rundir / "Model", ignore_errors=True)   # drop the bulky sandbox, keep the .npz
    return {"seed": int(seed), "snapshot": str(dest)}


def generate(run_one_fn, seeds=None, max_workers=None):
    """Generate one pinned annealing snapshot per seed, optionally in parallel."""
    seeds = list(seeds if seeds is not None else C.SEEDS[:C.N_SEEDS])
    Path(C.SNAPSHOT_DIR).mkdir(parents=True, exist_ok=True)
    if max_workers:
        with ProcessPoolExecutor(max_workers=int(max_workers)) as pool:
            return list(pool.map(_one, [(s, run_one_fn) for s in seeds]))
    return [_one((s, run_one_fn)) for s in seeds]


if __name__ == "__main__":
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # ParallelRuns
    from run_one import run_one
    for rec in generate(run_one, max_workers=len(C.SEEDS[:C.N_SEEDS])):
        print(rec)
