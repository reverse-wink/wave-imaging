import numpy as np
from wave_imaging.inverse.ugp_diagnostics import solve_tikhonov_complex


def test_lstsq_matches_normal_on_moderate_system() -> None:
    rng = np.random.default_rng(23)
    op = rng.standard_normal((24, 16)) + 0.2j * rng.standard_normal((24, 16))
    truth = np.linspace(-1.0, 1.0, 16, dtype=np.complex128)
    data = op @ truth

    m_norm = solve_tikhonov_complex(op, data, alpha=1e-3, method="normal")
    m_ls = solve_tikhonov_complex(op, data, alpha=1e-3, method="lstsq")
    assert np.allclose(m_norm, m_ls, rtol=1e-6, atol=1e-8)


def test_lstsq_with_prior_weight_is_finite() -> None:
    rng = np.random.default_rng(29)
    op = rng.standard_normal((20, 12)) + 0.1j * rng.standard_normal((20, 12))
    data = op @ np.ones(12, dtype=np.complex128)
    weights = np.linspace(0.5, 2.5, 12)
    m_ls = solve_tikhonov_complex(op, data, alpha=1e-2, prior_weight=weights, method="lstsq")
    assert np.all(np.isfinite(m_ls))
