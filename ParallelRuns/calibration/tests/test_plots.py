import csv
from pathlib import Path
from calibration import plots, config as C

def test_param_vs_outcome_writes_pngs(tmp_path):
    ens = tmp_path / "ensemble.csv"
    with open(ens, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["fitness", "mac_peak_count"] + C.FREE_PARAMS)
        w.writeheader()
        for i in range(10):
            row = {"fitness": float(i), "mac_peak_count": float(i * 10)}
            row.update({p: float(i) / 10 for p in C.FREE_PARAMS})
            w.writerow(row)
    paths = plots.param_vs_outcome(str(ens), tmp_path)
    assert len(paths) >= len(C.FREE_PARAMS)
    assert all(Path(p).exists() for p in paths)
