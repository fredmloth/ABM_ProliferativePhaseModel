from pathlib import Path

import benchmark_run
import plot_benchmark


def _fake_run_one_ok(overrides, run_id, keep=True, timeout=None):
    return {"run_id": run_id, "returncode": 0, "stderr_tail": ""}


def test_render_all_produces_both_plots(tmp_path):
    csv_path = tmp_path / "bench.csv"
    benchmark_run.run_benchmark(_fake_run_one_ok, csv_path, snapshot="/abs/snap.npz", steps=1000,
                                 proc_values=[1, 2], solver_proc_values=[1, 2], repeats=1)

    out_dir = tmp_path / "plots"
    paths = plot_benchmark.render_all(csv_path, out_dir)

    assert Path(paths["heatmap"]).is_file()
    assert Path(paths["baseline_bar"]).is_file()
    assert Path(paths["heatmap"]).stat().st_size > 0
    assert Path(paths["baseline_bar"]).stat().st_size > 0
