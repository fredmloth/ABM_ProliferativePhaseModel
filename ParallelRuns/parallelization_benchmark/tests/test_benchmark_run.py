from pathlib import Path

import pandas as pd

import benchmark_run


def test_build_combos_counts_and_shape():
    combos = benchmark_run.build_combos(proc_values=[1, 2], solver_proc_values=[1, 2], repeats=2)
    # per proc value: 2 baseline (solver off, x2 repeats) + 2*2=4 solver-on (x2 repeats) = 6 rows
    assert len(combos) == 12
    off = [c for c in combos if not c["use_parallel_solver"]]
    on = [c for c in combos if c["use_parallel_solver"]]
    assert len(off) == 4   # 2 proc values x 2 repeats
    assert len(on) == 8    # 2 proc values x 2 solver_proc values x 2 repeats
    assert all(c["n_solver_procs"] is None for c in off)
    assert all(c["n_solver_procs"] in (1, 2) for c in on)


def test_overrides_for_solver_off_omits_n_solver_procs():
    combo = {"number_of_processors": 4, "use_parallel_solver": False, "n_solver_procs": None, "repeat": 0}
    ov = benchmark_run._overrides_for(combo, snapshot="/abs/snap.npz", steps=1000)
    assert "n_solver_procs" not in ov
    assert ov["use_parallel_solver"] is False
    assert ov["number_of_processors"] == 4
    assert ov["nx"] == 200 and ov["ny"] == 200 and ov["steps"] == 1000
    assert ov["annealing_snapshot_path"] == "/abs/snap.npz"


def test_overrides_for_solver_on_includes_n_solver_procs():
    combo = {"number_of_processors": 4, "use_parallel_solver": True, "n_solver_procs": 8, "repeat": 0}
    ov = benchmark_run._overrides_for(combo, snapshot="/abs/snap.npz", steps=1000)
    assert ov["n_solver_procs"] == 8
    assert ov["use_parallel_solver"] is True


def _fake_run_one_ok(overrides, run_id, keep=True, timeout=None):
    return {"run_id": run_id, "returncode": 0, "stderr_tail": ""}


def test_run_benchmark_writes_csv_with_expected_rows(tmp_path):
    out_csv = tmp_path / "bench.csv"
    res = benchmark_run.run_benchmark(_fake_run_one_ok, out_csv, snapshot="/abs/snap.npz", steps=1000,
                                       proc_values=[1], solver_proc_values=[1], repeats=1)
    assert res["n_ok"] == res["n_total"] == 2   # 1 baseline + 1 solver-on combo
    df = pd.read_csv(out_csv)
    assert len(df) == 2
    for col in ["number_of_processors", "use_parallel_solver", "n_solver_procs", "repeat",
                "wall_seconds", "s_per_mcs", "returncode", "stderr_tail"]:
        assert col in df.columns


def test_run_benchmark_continues_after_one_combo_raises(tmp_path):
    calls = {"n": 0}

    def flaky_run_one(overrides, run_id, keep=True, timeout=None):
        calls["n"] += 1
        if calls["n"] == 1:
            raise TimeoutError("simulated transient failure")
        return {"run_id": run_id, "returncode": 0, "stderr_tail": ""}

    out_csv = tmp_path / "bench.csv"
    res = benchmark_run.run_benchmark(flaky_run_one, out_csv, snapshot="/abs/snap.npz", steps=1000,
                                       proc_values=[1], solver_proc_values=[1], repeats=1)
    assert res["n_total"] == 2
    assert res["n_ok"] == 1   # the first combo failed, the second succeeded
    df = pd.read_csv(out_csv)
    assert len(df) == 2
    assert (df["returncode"] != 0).sum() == 1


def test_run_benchmark_computes_s_per_mcs_from_wall_time(tmp_path, monkeypatch):
    times = iter([0.0, 5.0, 5.0, 7.0])   # first combo: 5s wall; second combo: 2s wall
    monkeypatch.setattr(benchmark_run.time, "perf_counter", lambda: next(times))

    out_csv = tmp_path / "bench.csv"
    benchmark_run.run_benchmark(_fake_run_one_ok, out_csv, snapshot="/abs/snap.npz", steps=1000,
                                 proc_values=[1], solver_proc_values=[1], repeats=1)
    df = pd.read_csv(out_csv)
    assert list(df["wall_seconds"]) == [5.0, 2.0]
    assert list(df["s_per_mcs"]) == [0.005, 0.002]
