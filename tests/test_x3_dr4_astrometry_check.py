"""Offline test: the 5-parameter AL check recovers injected parameters and an honest error model."""

import importlib.util
import math
from pathlib import Path

import numpy as np

spec = importlib.util.spec_from_file_location(
    "x3_dr4_astrometry_check", Path(__file__).parents[1] / "scripts" / "x3_dr4_astrometry_check.py"
)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)


def _fmt(values):
    return "(" + ", ".join(repr(float(v)) for v in values) + ")"


def _rows(sigma, seed=1, n_transit=70):
    rng = np.random.default_rng(seed)
    true = np.array([0.3, -0.2, 1.5, 2.0, -3.0])  # da*, dd, plx, pm_a*, pm_d (mas, mas/yr)
    rows = []
    for _ in range(n_transit):
        psi = rng.uniform(0, 360)
        t0 = rng.uniform(-2.7, 2.7)
        f = rng.uniform(-1, 1)
        ts = [(t0 + i * 4.85e-5) * mod.NS_PER_YEAR for i in range(10)]
        s, c = math.sin(math.radians(psi)), math.cos(math.radians(psi))
        w = [
            true[0] * s
            + true[1] * c
            + true[2] * f
            + (true[3] * s + true[4] * c) * t0
            + rng.normal(0, sigma)
            for _ in range(10)
        ]
        rows.append(
            {
                "parallax_factor_al": repr(float(f)),
                "centroid_pos_al": _fmt(w),
                "centroid_pos_error_al": _fmt([sigma] * 10),
                "used_by_agis_al": "(" + ", ".join(["true"] * 10) + ")",
                "scan_pos_angle": _fmt([psi] * 10),
                "obs_time_tcb": _fmt(ts),
            }
        )
    rows.append({"parallax_factor_al": ""})  # transit without AGIS solution is skipped
    return rows


def test_five_param_check_recovers_parallax_and_unit_chi2():
    rec = mod.five_param_check(mod.ccd_measurements(_rows(0.5)))
    assert rec["status"] == "ok"
    assert rec["n_ccd"] == 70 * 9  # SM CCD excluded
    assert abs(rec["parallax_mas"] - 1.5) < 0.1
    assert 0.85 < rec["chi2_red_ccd"] < 1.15
    assert abs(rec["sigma_al_transit_median_mas"] - 0.5 / 3) < 1e-9


def test_underestimated_errors_show_up():
    rows = _rows(0.5)
    for r in rows[:-1]:
        r["centroid_pos_error_al"] = _fmt([0.25] * 10)
    rec = mod.five_param_check(mod.ccd_measurements(rows))
    assert rec["chi2_red_ccd"] > 3
