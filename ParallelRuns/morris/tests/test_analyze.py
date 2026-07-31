import json
import numpy as np
import pandas as pd
import pytest
from morris import analyze, sampler, metrics, config as C

def _fake_outputs(tmp_path, screen="A", r=6, n_seeds=2, dominant=0, noise=0.0):
    """Write design/problem/runs CSVs where Y depends only on factor `dominant`."""
    problem, X = sampler.generate_design(screen, r=r)
    out = tmp_path
    out.mkdir(parents=True, exist_ok=True)
    (out / f"problem_{screen}.json").write_text(json.dumps(problem))
    design = pd.DataFrame(X, columns=problem["names"])
    design.insert(0, "row", range(len(X)))
    design.to_csv(out / f"design_{screen}.csv", index=False)

    rng = np.random.default_rng(0)
    rows = []
    for i, x in enumerate(X):
        for seed in C.SEEDS[:n_seeds]:
            rec = {"screen": screen, "row": i, "seed": seed,
                   "run_id": f"r{i}_s{seed}", "returncode": 0}
            for y in metrics.Y_COLUMNS:
                rec[y] = 10.0 * float(x[dominant]) + noise * rng.normal()
            rows.append(rec)
    pd.DataFrame(rows).to_csv(out / f"morris_runs_{screen}.csv", index=False)
    return problem, out

def test_indices_rank_the_dominant_factor_first(tmp_path):
    problem, out = _fake_outputs(tmp_path, dominant=0)
    res = analyze.analyze_screen("A", out)
    idx = pd.read_csv(res["indices_csv"])
    assert set(idx["output"]) == set(metrics.Y_COLUMNS)
    assert list(idx.columns) == ["output", "name", "mu", "mu_star", "sigma", "mu_star_conf"]
    sub = idx[idx["output"] == "col1_level"].sort_values("mu_star", ascending=False)
    assert sub.iloc[0]["name"] == problem["names"][0]

def test_noise_floor_reports_replicate_spread(tmp_path):
    _, out = _fake_outputs(tmp_path, noise=1.0)
    res = analyze.analyze_screen("A", out)
    noise = pd.read_csv(res["noise_csv"])
    assert set(noise["output"]) == set(metrics.Y_COLUMNS)
    assert (noise["mean_replicate_sd"] > 0).all()

def test_zero_noise_gives_zero_noise_floor(tmp_path):
    _, out = _fake_outputs(tmp_path, noise=0.0)
    res = analyze.analyze_screen("A", out)
    noise = pd.read_csv(res["noise_csv"])
    assert noise["mean_replicate_sd"].max() == pytest.approx(0.0, abs=1e-9)

def test_missing_rows_raise_a_listing_error(tmp_path):
    _, out = _fake_outputs(tmp_path)
    runs = pd.read_csv(out / "morris_runs_A.csv")
    runs.loc[runs["row"] == 3, metrics.Y_COLUMNS] = np.nan
    runs.to_csv(out / "morris_runs_A.csv", index=False)
    with pytest.raises(ValueError) as e:
        analyze.analyze_screen("A", out)
    assert "3" in str(e.value)
