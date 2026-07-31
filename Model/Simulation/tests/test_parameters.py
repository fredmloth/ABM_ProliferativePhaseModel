"""Tests for the updated load_init_params() in Parameters.py."""
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent.parent))

MINIMAL_PARAMS = {
    'pct_fib': 10.0, 'pct_myo': 14.0, 'pct_mono': 1.0,
    'pct_RM': 3.0, 'pct_M1': 0.4, 'pct_M2': 31.0,
    'field_init_max_PI': 1.0, 'field_init_max_AI': 1.0,
    'field_init_max_PDGF': 1.0, 'field_init_max_MMP': 1.0,
    'field_init_max_DAMPS': 1.0,
}


def _write_json(path, data):
    with open(path, 'w') as f:
        json.dump(data, f)


def test_load_init_params_returns_all_required_keys(tmp_path):
    """load_init_params must return all keys expected by WoundSteppable.start()."""
    import Parameters as param
    p = str(tmp_path / 'init_params.json')
    _write_json(p, MINIMAL_PARAMS)
    result = param.load_init_params(path=p)
    for key in MINIMAL_PARAMS:
        assert key in result, f"Missing key: {key}"


def test_load_init_params_values_match_json(tmp_path):
    """Values returned must match what was written to the JSON."""
    import Parameters as param
    p = str(tmp_path / 'init_params.json')
    _write_json(p, MINIMAL_PARAMS)
    result = param.load_init_params(path=p)
    assert abs(result['pct_M2'] - 31.0) < 1e-9
    assert abs(result['field_init_max_PI'] - 1.0) < 1e-9


def test_load_init_params_missing_file_raises(tmp_path):
    """If init_params.json does not exist, raise FileNotFoundError."""
    import Parameters as param
    missing = str(tmp_path / 'does_not_exist.json')
    with pytest.raises(FileNotFoundError, match="not found"):
        param.load_init_params(path=missing)


def test_p_phago_exists_and_in_range():
    """p_phago must exist and be a valid probability."""
    import Parameters as param
    assert hasattr(param, 'p_phago'), "p_phago missing from Parameters.py"
    assert 0 < param.p_phago <= 1.0, f"p_phago={param.p_phago} not in (0, 1]"
