import pandas as pd
from pathlib import Path
from morris import plots, metrics, sampler

def _fake_indices(tmp_path, screen="A"):
    problem = sampler.build_problem(screen)
    rows = [{"output": y, "name": n, "mu": 1.0, "mu_star": 1.0 + i,
             "sigma": 0.5 * (i + 1), "mu_star_conf": 0.1}
            for y in metrics.Y_COLUMNS for i, n in enumerate(problem["names"])]
    path = tmp_path / f"morris_indices_{screen}.csv"
    pd.DataFrame(rows).to_csv(path, index=False)
    return path

def test_heatmap_writes_a_png(tmp_path):
    path = plots.heatmap(_fake_indices(tmp_path), tmp_path, "A")
    assert Path(path).exists() and Path(path).stat().st_size > 0

def test_scatter_writes_one_png_per_output(tmp_path):
    paths = plots.mu_star_sigma_scatter(_fake_indices(tmp_path), tmp_path, "A")
    assert len(paths) == len(metrics.Y_COLUMNS)
    assert all(Path(p).exists() for p in paths)

def test_render_all_returns_every_path(tmp_path):
    _fake_indices(tmp_path, "A")
    paths = plots.render_all(tmp_path, "A")
    assert len(paths) == 1 + len(metrics.Y_COLUMNS)
    assert all(Path(p).exists() for p in paths)
