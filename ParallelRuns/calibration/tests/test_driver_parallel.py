"""Parallel-dispatch path test — needs a module-level (picklable) fake run_one, since
ProcessPoolExecutor on macOS defaults to 'spawn' and can't ship a closure to a subprocess."""
import csv
import shutil
import tempfile
from pathlib import Path

import pandas as pd

from calibration import driver, config as C


def _fake_run_one(overrides, run_id, keep=False):
    """Writes synthetic, non-degenerate CSVs so fitness_from returns a finite number — no CC3D."""
    base = Path(tempfile.gettempdir()) / "calib_parallel_test" / run_id
    run = base / "runs" / "20260101_000000"
    run.mkdir(parents=True, exist_ok=True)
    mcs = [C.BIOLOGY_START_MCS + i * C.MCS_PER_DAY for i in range(3)]
    with open(run / "cell_counts.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["mcs", "n_fib", "n_myofib", "n_mono", "n_RM", "n_M1", "n_M2", "n_dead",
                    "necrotic_width_mm"])
        for i, m in enumerate(mcs):
            w.writerow([m, 10, 10, 0, 10 * (i + 1), 5, 5, 0, 6.9 - i])
    with open(run / "myofib_regions.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["mcs", "myofib_marginal", "myofib_middle", "myofib_outside"])
        for i, m in enumerate(mcs):
            w.writerow([m, 5 * (i + 1), (i + 1), 0])
    return {"run_id": run_id, "returncode": 0, "results_dir": str(base), "fitness": None}


def test_parallel_dispatch_logs_all_evals_and_respects_popsize(tmp_path):
    shutil.rmtree(Path(tempfile.gettempdir()) / "calib_parallel_test", ignore_errors=True)
    orig_gens, orig_seeds = C.MAX_GENERATIONS, C.N_SEEDS
    try:
        C.MAX_GENERATIONS = 1
        C.N_SEEDS = 2
        res = driver.run_calibration(run_one_fn=_fake_run_one, out_dir=tmp_path,
                                      max_workers=2, popsize=3)
        assert (tmp_path / "ensemble.csv").exists()
        df = pd.read_csv(tmp_path / "ensemble.csv")
        assert len(df) == 3 * 2  # popsize * N_SEEDS for 1 generation
        assert (df["fitness"] < 1e6).all()  # non-degenerate synthetic data shouldn't hit PENALTY
        assert set(df["cand"]) == {0, 1, 2}
        assert set(df["seed"]) == {1, 2}
        for col in ("sse_range_mac", "sse_range_myo", "mac_fold_ratio", "myofib_marg_fold_ratio"):
            assert df[col].notna().all(), f"{col} missing/NaN in ensemble.csv"
        assert res["best_params"] is not None
    finally:
        C.MAX_GENERATIONS, C.N_SEEDS = orig_gens, orig_seeds
        shutil.rmtree(Path(tempfile.gettempdir()) / "calib_parallel_test", ignore_errors=True)
