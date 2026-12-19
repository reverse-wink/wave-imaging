import numpy as np
from wave_imaging.inverse.ugp_diagnostics import (
    select_alpha_morozov,
    solve_irls_magnitude_weighted,
    solve_irls_tv_proxy,
)


def test_morozov_flags_infeasible_targets() -> None:
    rng = np.random.default_rng(7)
    op = rng.standard_normal((16, 12)) + 0.05j * rng.standard_normal((16, 12))
    data = op @ np.ones(12, dtype=np.complex128)
    alphas = np.logspace(-6, 0, 8)

    too_small = select_alpha_morozov(op, data, alphas, noise_norm=1e-15, tau=1.0)
    too_large = select_alpha_morozov(op, data, alphas, noise_norm=1e12, tau=1.0)

    assert too_small.feasible is False
    assert too_large.feasible is False


def test_irls_alias_matches_magnitude_weighted() -> None:
    rng = np.random.default_rng(11)
    op = rng.standard_normal((16, 12)) + 0.05j * rng.standard_normal((16, 12))
    data = op @ np.linspace(0.0, 1.0, 12, dtype=np.complex128)
    a = solve_irls_magnitude_weighted(op, data, alpha=1e-2, n_iters=3)
    b = solve_irls_tv_proxy(op, data, alpha=1e-2, n_iters=3)
    assert np.allclose(a, b)
