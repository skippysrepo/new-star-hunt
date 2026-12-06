import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import ztf_eclipse_scan as S  # noqa: E402


def light_curve(period=5.3, depth=0.5, sec_depth=0.0, n=700, seed=1):
    """Synthetic detached EB sampled like a survey: one point per night-ish over ~1500 d."""
    rng = np.random.default_rng(seed)
    t = np.sort(58200 + rng.uniform(0, 1500, n))
    ph = ((t - 58200.3) / period) % 1.0
    m = 16.0 + rng.normal(0, 0.02, n)
    m[np.abs((ph + 0.5) % 1 - 0.5) < 0.01] += depth
    m[np.abs(ph - 0.5) < 0.01] += sec_depth
    return t, m, np.full(n, 0.02), np.zeros(n, int)


def test_select_dips_rejects_flat_star_and_keeps_eclipser():
    t, m, e, f = light_curve()
    assert S._select_dips(t, 16 + np.random.default_rng(2).normal(0, 0.02, t.size), e, f, set()) is None
    sel = S._select_dips(t, m, e, f, set())
    assert sel is not None and sel[5] >= 6 and sel[6] >= 4


def test_p2_test_doubles_unequal_eclipses_and_keeps_equal_ones():
    P = 5.3
    for sec, doubled in ((0.25, True), (0.5, False)):
        t, m, e, f = light_curve(period=P, depth=0.5, sec_depth=sec)
        dm = m - np.median(m)
        c = (((58200.3 - t[0]) / (P / 2)) % 1.0)
        best = dict(freq=2 / P, period=P / 2, center=c, width=0.04, n_in=10, depth_in=0.4, score=1.0)
        out = S._p2_test(dict(best), t, dm, 0.02)
        assert out["period_doubled"] is doubled
        if doubled:
            assert abs(out["period"] - P) < 1e-9 and out["depth_in"] > 0.4


def test_scan_star_recovers_period_and_secondary():
    t, m, e, f = light_curve(period=5.3, depth=0.5, sec_depth=0.2)
    r = S.scan_star(1, 10.0, 20.0, t, m, e, f, set())
    assert r is not None
    assert abs(r["period"] / 5.3 - 1) < 2e-3
    assert r["depth_in"] > 0.3
    assert abs(r["sec_phase"] - 0.5) < 0.03
