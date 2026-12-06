import importlib.util
from pathlib import Path

import numpy as np

SCRIPT = Path(__file__).resolve().parents[1] / "scripts/tess_eclipse_confirm.py"


def _mod():
    spec = importlib.util.spec_from_file_location("tess_eclipse_confirm", SCRIPT)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def test_cube_running_median_matches_per_pixel():
    m = _mod()
    rng = np.random.default_rng(3)
    t = np.sort(rng.uniform(0, 10, 400))
    cube = rng.normal(100, 5, (400, 3, 4))
    rm = m.running_median(t, cube, 2.0)
    for j in range(3):
        for i in range(4):
            assert np.array_equal(rm[:, j, i], m.running_median(t, cube[:, j, i], 2.0))


def test_running_median_window_is_centred_and_inclusive():
    m = _mod()
    t = np.arange(10.0)
    y = np.arange(10.0) ** 2
    out = m.running_median(t, y, 2.0)
    assert out[0] == np.median(y[:2])
    assert out[5] == np.median(y[4:7])
