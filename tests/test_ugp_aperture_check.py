import numpy as np
from experiments.benchmarks.ugp_aperture_check import run_aperture_case


def test_aperture_tv_check_finite_and_ordered() -> None:
    full = run_aperture_case("full_360", np.linspace(0.0, 360.0, 6, endpoint=False), seed=7)
    limited = run_aperture_case("limited_180", np.linspace(0.0, 180.0, 4, endpoint=True), seed=7)
    assert np.isfinite(full["rel_l2"]) and np.isfinite(limited["rel_l2"])
    assert full["rel_l2"] <= limited["rel_l2"] + 0.25
