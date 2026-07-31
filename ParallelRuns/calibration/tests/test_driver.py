import numpy as np
from calibration import driver, config as C

def test_denorm_maps_bounds_and_rounds_ints():
    ov = driver.denorm([0.0] * len(C.FREE_PARAMS))
    assert ov["p_phago"] == 0.0                 # lower bound
    ov = driver.denorm([1.0] * len(C.FREE_PARAMS))
    assert ov["monocyte_recruitment_count"] == 20 and isinstance(ov["monocyte_recruitment_count"], int)

def test_cmaes_minimizes_analytic_objective(tmp_path):
    # A convex objective with a known optimum at normalized 0.7 in every dimension.
    # evaluate_fn bypasses run_one/CC3D entirely and returns (fitness, observables).
    target = 0.7
    def evaluate_fn(x_norm):
        f = float(np.sum((np.asarray(x_norm) - target) ** 2))
        return f, {"probe": f}
    res = driver.run_calibration(evaluate_fn=evaluate_fn, out_dir=tmp_path)
    # best normalized vector should be close to the optimum in every dimension
    best_norm = res["best_norm"]
    assert np.allclose(best_norm, target, atol=0.1)
    assert (tmp_path / "ensemble.csv").exists()
