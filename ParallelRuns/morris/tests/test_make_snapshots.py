import pytest
from pathlib import Path
from morris import make_snapshots, config as C

def test_overrides_run_far_enough_to_trigger_the_save():
    ov = make_snapshots.snapshot_overrides(1)
    # save_annealing_snapshot() fires at _biology_true_start_mcs; the run must pass it.
    assert ov["steps"] >= C.BIOLOGY_START_FRESH_MCS + 1
    assert ov["seed"] == 1

def test_overrides_carry_the_fixed_screen_b_conditions():
    ov = make_snapshots.snapshot_overrides(2)
    assert ov["wound_width_pct"] == 60
    assert ov["Dcpinf"] == C.FIXED_OVERRIDES["Dcpinf"]
    # A snapshot must NOT itself be loaded while generating one.
    assert "annealing_snapshot_path" not in ov

def test_generate_copies_one_snapshot_per_seed(tmp_path, monkeypatch):
    monkeypatch.setattr(C, "SNAPSHOT_DIR", str(tmp_path / "snaps"))
    monkeypatch.setattr(C, "snapshot_path",
                        lambda seed: str(tmp_path / "snaps" / f"screenB_seed{int(seed)}.npz"))

    def _fn(overrides, run_id, keep=True, model_dir=None):
        assert keep, "the sandbox must be kept — the snapshot lives inside it"
        sim = tmp_path / run_id / "Model" / "Simulation"
        sim.mkdir(parents=True)
        (sim / "annealing_snapshot.npz").write_bytes(b"stub-" + run_id.encode())
        return {"run_id": run_id, "returncode": 0,
                "results_dir": str(tmp_path / run_id / "Results"), "stderr_tail": "",
                "rundir": str(tmp_path / run_id)}

    res = make_snapshots.generate(_fn, seeds=[1, 2])
    assert len(res) == 2
    for seed in (1, 2):
        p = Path(C.snapshot_path(seed))
        assert p.exists() and p.read_bytes().startswith(b"stub-")
    # Distinct seeds must not overwrite each other.
    assert Path(C.snapshot_path(1)).read_bytes() != Path(C.snapshot_path(2)).read_bytes()

def test_failed_generation_raises_rather_than_leaving_a_gap(tmp_path, monkeypatch):
    monkeypatch.setattr(C, "SNAPSHOT_DIR", str(tmp_path / "snaps"))
    monkeypatch.setattr(C, "snapshot_path",
                        lambda seed: str(tmp_path / "snaps" / f"screenB_seed{int(seed)}.npz"))
    def _fn(overrides, run_id, keep=True, model_dir=None):
        return {"run_id": run_id, "returncode": 1, "results_dir": "", "stderr_tail": "boom",
                "rundir": str(tmp_path / run_id)}
    with pytest.raises(RuntimeError):
        make_snapshots.generate(_fn, seeds=[1])

def test_generate_works_without_rundir_key_matching_real_run_one_shape(tmp_path, monkeypatch):
    monkeypatch.setattr(C, "SNAPSHOT_DIR", str(tmp_path / "snaps"))
    monkeypatch.setattr(C, "snapshot_path",
                        lambda seed: str(tmp_path / "snaps" / f"screenB_seed{int(seed)}.npz"))

    def _fn(overrides, run_id, keep=True, model_dir=None):
        # Exactly run_one.py's real return shape: no "rundir" key at all.
        sim = tmp_path / run_id / "Model" / "Simulation"
        sim.mkdir(parents=True)
        (sim / "annealing_snapshot.npz").write_bytes(b"stub-" + run_id.encode())
        return {"run_id": run_id, "returncode": 0,
                "results_dir": str(tmp_path / run_id / "Results"),
                "fitness": None, "stderr_tail": ""}

    res = make_snapshots.generate(_fn, seeds=[1, 2])
    assert len(res) == 2
    for seed in (1, 2):
        p = Path(C.snapshot_path(seed))
        assert p.exists() and p.read_bytes().startswith(b"stub-")
    # Distinct seeds must not overwrite each other.
    assert Path(C.snapshot_path(1)).read_bytes() != Path(C.snapshot_path(2)).read_bytes()

def test_returncode_zero_but_npz_missing_raises(tmp_path, monkeypatch):
    monkeypatch.setattr(C, "SNAPSHOT_DIR", str(tmp_path / "snaps"))
    monkeypatch.setattr(C, "snapshot_path",
                        lambda seed: str(tmp_path / "snaps" / f"screenB_seed{int(seed)}.npz"))

    def _fn(overrides, run_id, keep=True, model_dir=None):
        # "Succeeds" but never writes annealing_snapshot.npz anywhere.
        (tmp_path / run_id / "Model" / "Simulation").mkdir(parents=True)
        return {"run_id": run_id, "returncode": 0,
                "results_dir": str(tmp_path / run_id / "Results"),
                "fitness": None, "stderr_tail": ""}

    with pytest.raises(RuntimeError):
        make_snapshots.generate(_fn, seeds=[1])
    assert not Path(C.snapshot_path(1)).exists()
