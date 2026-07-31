import json
import numpy as np
import pandas as pd
import pytest
from morris import runner, sampler, metrics, config as C

def _fake_run_one(results_by_run_id):
    """Build a run_one stand-in that reports success and hands back a prepared results dir."""
    def _fn(overrides, run_id, keep=True, model_dir=None):
        return {"run_id": run_id, "returncode": 0,
                "results_dir": str(results_by_run_id[run_id]), "stderr_tail": ""}
    return _fn

WIN_A = C.window_for("A")

def _make_results(tmp_path, run_id, col1_level):
    run = tmp_path / run_id / "runs" / "20260729_000000"
    run.mkdir(parents=True)
    mcs = np.linspace(0, WIN_A["mcs_end"], 25).astype(int)
    frac = mcs / WIN_A["mcs_end"]
    pd.DataFrame({"mcs": mcs, "n_fib": 50, "n_myofib": 10, "n_mono": 5, "n_RM": 5,
                  "n_M1": 20, "n_M2": 10, "n_dead": 100}).to_csv(run / "cell_counts.csv", index=False)
    pd.DataFrame({"mcs": mcs, "PI": 0.0, "AI": 0.0, "PDGF": 0.0, "MMP": 0.0, "DAMPS": 0.0,
                  "col1": col1_level * frac, "col3": 0.0}).to_csv(run / "field_means.csv", index=False)
    pd.DataFrame({"mcs": mcs, "phago_dead": (10 * frac).astype(int)}).to_csv(
        run / "events_cumulative.csv", index=False)
    return tmp_path / run_id

def test_run_design_writes_design_problem_and_runs(tmp_path):
    problem, X = sampler.generate_design("A", r=2)
    ids = {f"morrisA_r{row:04d}_s{seed}": _make_results(tmp_path, f"morrisA_r{row:04d}_s{seed}", 1.0)
           for row in range(len(X)) for seed in C.SEEDS[:2]}
    out = tmp_path / "out"
    res = runner.run_design("A", _fake_run_one(ids), out, r=2, n_seeds=2)

    assert res["n_ok"] == res["n_total"] == len(X) * 2
    design = pd.read_csv(res["design_csv"])
    assert len(design) == len(X)
    assert list(design.columns) == ["row"] + problem["names"]
    saved = json.loads((out / "problem_A.json").read_text())
    assert saved["names"] == problem["names"]

    runs = pd.read_csv(res["runs_csv"])
    assert len(runs) == len(X) * 2
    for col in ["screen", "row", "seed", "run_id", "returncode"] + metrics.Y_COLUMNS:
        assert col in runs.columns
    assert runs["col1_level"].notna().all()

def test_failed_run_records_nan_metrics_without_aborting(tmp_path):
    problem, X = sampler.generate_design("A", r=1)
    def _fn(overrides, run_id, keep=True, model_dir=None):
        return {"run_id": run_id, "returncode": 1, "results_dir": str(tmp_path / "missing"),
                "stderr_tail": "boom"}
    res = runner.run_design("A", _fn, tmp_path / "out", r=1, n_seeds=1)
    runs = pd.read_csv(res["runs_csv"])
    assert res["n_ok"] == 0 and len(runs) == len(X)
    assert runs["col1_level"].isna().all()

def test_screen_a_overrides_carry_steps_seed_and_no_snapshot(tmp_path):
    seen = []
    def _fn(overrides, run_id, keep=True, model_dir=None):
        seen.append(overrides)
        return {"run_id": run_id, "returncode": 1, "results_dir": str(tmp_path / "x"),
                "stderr_tail": ""}
    runner.run_design("A", _fn, tmp_path / "out", r=1, n_seeds=2)
    assert all(o["steps"] == WIN_A["run_steps"] for o in seen)
    assert {o["seed"] for o in seen} == set(C.SEEDS[:2])
    assert all(o["wound_width_pct"] == 60 for o in seen)
    # Screen A varies the composition and depth a snapshot would bake in, so it must anneal fresh.
    assert all("annealing_snapshot_path" not in o for o in seen)

def test_screen_b_pins_one_snapshot_per_seed(tmp_path, monkeypatch):
    snap_dir = tmp_path / "snaps"
    snap_dir.mkdir()
    for s in C.SEEDS[:2]:
        (snap_dir / f"screenB_seed{s}.npz").write_bytes(b"stub")
    monkeypatch.setattr(C, "snapshot_path", lambda seed: str(snap_dir / f"screenB_seed{int(seed)}.npz"))
    seen = []
    def _fn(overrides, run_id, keep=True, model_dir=None):
        seen.append(overrides)
        return {"run_id": run_id, "returncode": 1, "results_dir": str(tmp_path / "x"),
                "stderr_tail": ""}
    runner.run_design("B", _fn, tmp_path / "out", r=1, n_seeds=2)
    # Same seed always gets the same snapshot, across every design row (common random numbers).
    by_seed = {}
    for o in seen:
        by_seed.setdefault(o["seed"], set()).add(o["annealing_snapshot_path"])
    assert all(len(v) == 1 for v in by_seed.values())
    assert len({next(iter(v)) for v in by_seed.values()}) == 2   # distinct snapshot per seed
    assert all(o["steps"] == C.window_for("B")["run_steps"] for o in seen)

def test_screen_b_without_snapshots_fails_loudly(tmp_path, monkeypatch):
    monkeypatch.setattr(C, "snapshot_path", lambda seed: str(tmp_path / f"missing_{seed}.npz"))
    def _fn(overrides, run_id, keep=True, model_dir=None):
        raise AssertionError("must not run any simulation when a snapshot is missing")
    with pytest.raises(FileNotFoundError):
        runner.run_design("B", _fn, tmp_path / "out", r=1, n_seeds=1)

def test_run_one_raising_records_nan_row_without_aborting_the_batch(tmp_path):
    """A run_one_fn that raises (e.g. subprocess.TimeoutExpired) must not kill the rest of the sweep."""
    problem, X = sampler.generate_design("A", r=1)
    def _fn(overrides, run_id, keep=True, model_dir=None):
        raise TimeoutError("simulated transient failure")
    res = runner.run_design("A", _fn, tmp_path / "out", r=1, n_seeds=1)
    runs = pd.read_csv(res["runs_csv"])
    assert res["n_ok"] == 0 and len(runs) == len(X)
    assert runs["col1_level"].isna().all()
    assert (runs["returncode"] != 0).all()
